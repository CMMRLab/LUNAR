"""Read LUNAR mode settings as data. Never import a selected Python file.

Use module = import_file(path) for existing GUIs or mode = read_mode(path).
Only plain assignments, data literals, prior names, simple interpolation
and mode['key'] overrides. Optional restricted wild_switching rules. Python 3.8 or newer.
"""
import ast
import io
import math
import inspect
import operator
import string
import tokenize
from types import SimpleNamespace

MAX_BYTES = 65536
MAX_TOKENS = 6000
MAX_DEPTH = 40
MAX_ITEMS = 20000
MAX_TEXT = 1000000


class ModeError(ValueError):
    """Invalid or unsupported LUNAR mode setting."""


def _make_switch(fn, allowed, error):
    """Validate the entire rule, including branches that might never run."""
    args = fn.args
    if (fn.name != 'wild_switching' or fn.decorator_list or fn.returns
            or getattr(fn, 'type_params', []) or args.posonlyargs or args.vararg
            or args.kwarg or args.kwonlyargs or args.defaults
            or any(a.annotation for a in args.args)):
        error(fn, 'expected a plain wild_switching function without defaults')
    names = [a.arg for a in args.args]
    if ('mode' not in names or len(set(names)) != len(names)
            or any(name.startswith('__') for name in names)):
        error(fn, 'expected distinct parameters including mode')
    signature = inspect.Signature([inspect.Parameter(n, inspect.Parameter.POSITIONAL_OR_KEYWORD)
                                   for n in names])
    last = fn.body[-1]
    if not (isinstance(last, ast.Return) and isinstance(last.value, ast.Name)
            and last.value.id == 'mode'):
        error(fn, 'wild_switching must end with return mode')

    def index_of(node):
        key = node.slice
        if hasattr(ast, 'Index') and isinstance(key, ast.Index): key = key.value
        if isinstance(key, ast.Constant) and type(key.value) in (int, str):
            return key.value
        if (isinstance(key, ast.UnaryOp) and isinstance(key.op, ast.USub)
                and isinstance(key.operand, ast.Constant) and type(key.operand.value) is int):
            return -key.operand.value
        error(node, 'expected a fixed string key or integer index')

    def mode_key(node):
        if not isinstance(node.value, ast.Name) or node.value.id != 'mode':
            error(node, 'only direct mode keys are writable')
        key = index_of(node)
        if type(key) is not str or key == 'wild_switching':
            error(node, 'invalid mode key')
        return key

    comparisons = {ast.Eq: operator.eq, ast.NotEq: operator.ne, ast.Lt: operator.lt,
                   ast.LtE: operator.le, ast.Gt: operator.gt, ast.GtE: operator.ge,
                   ast.In: lambda a, b: a in b, ast.NotIn: lambda a, b: a not in b}

    def check_expr(node, depth=0):
        if depth > MAX_DEPTH: error(node, 'rule too deep')
        if isinstance(node, ast.Constant) and type(node.value) in (str, int, float, bool, type(None)):
            if type(node.value) is float and not math.isfinite(node.value):
                error(node, 'nonfinite number')
            return
        if isinstance(node, ast.Name) and node.id != 'mode' and not node.id.startswith('__'):
            return
        if isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name):
            if node.value.id == 'mode': mode_key(node)
            else: index_of(node)
            return
        if isinstance(node, (ast.List, ast.Tuple)):
            for item in node.elts: check_expr(item, depth+1)
            return
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd, ast.Not)):
            check_expr(node.operand, depth+1)
            return
        if isinstance(node, ast.BoolOp):
            for item in node.values: check_expr(item, depth+1)
            return
        if isinstance(node, ast.Compare) and all(type(op) in comparisons for op in node.ops):
            for item in [node.left] + node.comparators: check_expr(item, depth+1)
            return
        error(node, 'unsupported rule expression ' + type(node).__name__)

    def check_target(node):
        if isinstance(node, ast.Name) and node.id not in names and not node.id.startswith('__'):
            return
        if isinstance(node, ast.Subscript):
            if mode_key(node) not in allowed: error(node, 'mode key not approved for switching')
            return
        if isinstance(node, ast.Tuple) and all(isinstance(v, ast.Name) for v in node.elts):
            for item in node.elts: check_target(item)
            return
        error(node, 'expected a local name or approved mode key')

    def check_body(body, depth=0):
        if depth > MAX_DEPTH: error(fn, 'too many nested conditions')
        for stmt in body:
            if isinstance(stmt, ast.Assign) and len(stmt.targets) == 1:
                check_target(stmt.targets[0])
                check_expr(stmt.value)
            elif isinstance(stmt, ast.If):
                check_expr(stmt.test)
                check_body(stmt.body, depth+1)
                check_body(stmt.orelse, depth+1)
            elif (isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Constant)
                  and type(stmt.value.value) is str):
                continue
            else:
                error(stmt, 'unsupported rule statement ' + type(stmt).__name__)

    check_body(fn.body[:-1])

    def wild_switching(*values, **keywords):
        local = signature.bind(*values, **keywords).arguments
        mode = local.pop('mode')
        if type(mode) is not dict or any(type(k) is not str for k in mode):
            error(fn, 'mode must be a plain dictionary with string keys')
        pending = {}
        remaining = MAX_ITEMS
        characters = MAX_TEXT

        # Copy plain data only. Never invoke caller-supplied object methods.
        def plain(node, value, depth=0):
            nonlocal remaining, characters
            remaining -= 1
            if type(value) is str: characters -= len(value)
            if remaining < 0 or characters < 0 or depth > MAX_DEPTH:
                error(node, 'rule value exceeds size limits')
            if type(value) in (list, tuple):
                return type(value)(plain(node, x, depth+1) for x in value)
            if type(value) is float and not math.isfinite(value): error(node, 'nonfinite number')
            if type(value) not in (str, int, float, bool, type(None)):
                error(node, 'expected plain scalar, list or tuple')
            return value

        for name in local: local[name] = plain(fn, local[name])

        def read(node):
            if isinstance(node, ast.Constant): return node.value
            if isinstance(node, ast.Name):
                if node.id not in local: error(node, 'undefined local ' + node.id)
                return plain(node, local[node.id])
            if isinstance(node, ast.Subscript):
                name, key = node.value.id, index_of(node)
                if name == 'mode':
                    if key not in mode: error(node, 'missing mode key ' + key)
                    return plain(node, pending.get(key, mode[key]))
                if name not in local: error(node, 'undefined local ' + name)
                try: return plain(node, local[name][key])
                except (IndexError, TypeError): error(node, 'invalid or missing index')
            if isinstance(node, (ast.List, ast.Tuple)):
                result = [read(v) for v in node.elts]
                return tuple(result) if isinstance(node, ast.Tuple) else result
            if isinstance(node, ast.UnaryOp):
                value = read(node.operand)
                if isinstance(node.op, ast.Not): return not value
                if type(value) not in (float, int): error(node, 'expected number')
                return -value if isinstance(node.op, ast.USub) else value
            if isinstance(node, ast.BoolOp):
                for item in node.values:
                    result = read(item)
                    if bool(result) == isinstance(node.op, ast.Or): break
                return result
            if isinstance(node, ast.Compare):
                left = read(node.left)
                for op, other in zip(node.ops, node.comparators):
                    right = read(other)
                    try: match = comparisons[type(op)](left, right)
                    except TypeError: error(node, 'incompatible comparison, check wildcard types')
                    if not match: return False
                    left = right
                return True
            error(node, 'invalid expression')

        def run(body):
            for stmt in body:
                if isinstance(stmt, ast.If):
                    run(stmt.body if read(stmt.test) else stmt.orelse)
                elif isinstance(stmt, ast.Assign):
                    target = stmt.targets[0]
                    value = read(stmt.value)
                    if isinstance(target, ast.Name): local[target.id] = value
                    elif isinstance(target, ast.Tuple):
                        if type(value) not in (list, tuple) or len(value) != len(target.elts):
                            error(stmt, 'unpacking requires matching lengths')
                        for name, item in zip(target.elts, value): local[name.id] = item
                    else:
                        key = mode_key(target)
                        if key not in mode: error(target, 'cannot add mode key ' + key)
                        pending[key] = plain(target, value)

        run(fn.body[:-1])
        mode.update(pending)
        return mode

    wild_switching.__signature__ = signature
    return wild_switching


def parse_mode(source, filename='<mode>', *, allowed_updates=()):
    """Parse UTF-8 text and return the mode dictionary."""
    if not isinstance(source, str):
        raise TypeError('Expected mode source text')
    if len(source) > MAX_BYTES or len(source.encode('utf-8')) > MAX_BYTES:
        raise ModeError(f'{filename}: mode file exceeds {MAX_BYTES} bytes')

    def error(node, message):
        raise ModeError(f'{filename}:{getattr(node, "lineno", 1)}: {message}')

    # Bound the input before building a syntax tree.
    try:
        tokens = tokenize.generate_tokens(io.StringIO(source).readline)
        for count, token in enumerate(tokens, 1):
            if count > MAX_TOKENS:
                raise ModeError(f'{filename}: too many tokens')
            if token.type == tokenize.NUMBER and len(token.string) > 128:
                raise ModeError(f'{filename}:{token.start[0]}: number too long')
        tree = ast.parse(source, filename=str(filename), mode='exec')
    except (SyntaxError, tokenize.TokenError, RecursionError, OverflowError) as exc:
        raise ModeError(f'{filename}: invalid mode syntax ({exc})') from exc

    variables = {}
    items = 0
    text_size = 0

    # Count expanded values too, including repeated references and substitutions.
    def charge(node, value):
        nonlocal items, text_size
        items += 1
        if isinstance(value, str): text_size += len(value)
        if items > MAX_ITEMS or text_size > MAX_TEXT:
            error(node, 'expanded mode exceeds size limit')
        return value

    def copy_value(node, value, depth):
        if depth > MAX_DEPTH: error(node, 'settings nested too deeply')
        charge(node, value)
        if isinstance(value, dict):
            return {charge(node, k): copy_value(node, v, depth+1) for k, v in value.items()}
        if isinstance(value, (list, tuple)):
            return type(value)(copy_value(node, v, depth+1) for v in value)
        return value

    def scalar(node, value):
        if type(value) not in (str, int, float, bool, type(None)):
            error(node, 'interpolation requires a scalar')
        return charge(node, str(value))

    # Parse fields ourselves. Never let a format field traverse attributes or indices.
    def interpolate(node, depth):
        func = node.func
        if not (isinstance(func, ast.Attribute) and func.attr == 'format'
                and isinstance(func.value, ast.Constant) and type(func.value.value) is str):
            error(node, 'only literal string .format() is supported')
        args = [read(arg, depth+1) for arg in node.args]
        kwargs = {}
        for kw in node.keywords:
            if kw.arg is None or kw.arg in kwargs: error(node, 'invalid format keyword')
            kwargs[kw.arg] = read(kw.value, depth+1)
        try:
            fields = list(string.Formatter().parse(func.value.value))
        except ValueError:
            error(node, 'invalid format string')
        parts = []
        index = 0
        numbered = False
        for literal, field, spec, conversion in fields:
            parts.append(literal)
            if field is None: continue
            if spec or conversion: error(node, 'format specifications and conversions disabled')
            if field == '':
                if numbered or index >= len(args): error(node, 'invalid positional field')
                value = args[index]
                index += 1
            elif field.isdecimal() and len(field) <= 6:
                numbered = True
                if index or int(field) >= len(args): error(node, 'invalid numbered field')
                value = args[int(field)]
            elif field.isidentifier() and field in kwargs:
                value = kwargs[field]
            else:
                error(node, 'unsupported or unknown format field')
            parts.append(scalar(node, value))
        return charge(node, ''.join(parts))

    def read(node, depth=0):
        if depth > MAX_DEPTH: error(node, 'settings nested too deeply')
        if isinstance(node, ast.Constant):
            value = node.value
            if type(value) not in (str, int, float, bool, type(None)):
                error(node, 'unsupported literal')
            if type(value) is float and not math.isfinite(value):
                error(node, 'nonfinite number')
            return charge(node, value)
        if isinstance(node, ast.Name):
            if node.id not in variables: error(node, f'unknown name {node.id}')
            return copy_value(node, variables[node.id], depth)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            value = read(node.operand, depth+1)
            if type(value) not in (int, float): error(node, 'expected number')
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, (ast.List, ast.Tuple)):
            values = [read(item, depth+1) for item in node.elts]
            return charge(node, tuple(values) if isinstance(node, ast.Tuple) else values)
        if isinstance(node, ast.Dict):
            result = {}
            for key, item in zip(node.keys, node.values):
                if key is None: error(node, 'dictionary unpacking disabled')
                name = read(key, depth+1)
                if type(name) not in (str, int, float): error(key, 'invalid key')
                if name in result: error(key, f'duplicate key {name!r}')
                result[name] = read(item, depth+1)
            return charge(node, result)
        if isinstance(node, ast.JoinedStr):
            parts = []
            for part in node.values:
                if isinstance(part, ast.FormattedValue):
                    if part.conversion != -1 or part.format_spec is not None:
                        error(part, 'f-string conversions and specifications disabled')
                    if not isinstance(part.value, ast.Name):
                        error(part, 'only simple names allowed in f-strings')
                    parts.append(scalar(part, read(part.value, depth+1)))
                elif isinstance(part, ast.Constant) and type(part.value) is str:
                    parts.append(part.value)
                else: error(node, 'invalid f-string')
            return charge(node, ''.join(parts))
        if isinstance(node, ast.Call): return interpolate(node, depth)
        error(node, f'unsupported expression {type(node).__name__}')

    if isinstance(allowed_updates, str): raise TypeError('Pass a collection of keys')
    allowed = frozenset(allowed_updates)
    switch = None
    linked = False
    for statement in tree.body:
        if isinstance(statement, ast.FunctionDef):
            if not allowed or switch is not None:
                error(statement, 'switching disabled or duplicate function')
            switch = _make_switch(statement, allowed, error)
            continue
        if (isinstance(statement, ast.Expr) and isinstance(statement.value, ast.Constant)
                and isinstance(statement.value.value, str)):
            continue  # Documentation
        if not isinstance(statement, ast.Assign) or len(statement.targets) != 1:
            error(statement, 'expected a single assignment')
        target = statement.targets[0]
        if isinstance(target, ast.Name) and not target.id.startswith('__'):
            if target.id == 'wild_switching': error(target, 'reserved function name')
            if target.id == 'mode':
                linked = False
                data = statement.value
                if isinstance(data, ast.Dict):
                    for i, item in enumerate(data.values):
                        if isinstance(item, ast.Name) and item.id == 'wild_switching':
                            key = data.keys[i]
                            if (not switch or not isinstance(key, ast.Constant)
                                    or key.value != 'wild_switching'):
                                error(item, 'expected a declared wild_switching rule')
                            data.values[i] = ast.copy_location(ast.Constant(value=None), item)
                            linked = True
            variables[target.id] = read(statement.value)
        elif (isinstance(target, ast.Subscript) and isinstance(target.value, ast.Name)
              and target.value.id == 'mode' and isinstance(variables.get('mode'), dict)):
            key = target.slice
            if hasattr(ast, 'Index') and isinstance(key, ast.Index): key = key.value
            if not isinstance(key, ast.Constant) or type(key.value) is not str:
                error(target, 'mode override requires a literal string key')
            if key.value == 'wild_switching': error(key, 'reserved function key')
            variables['mode'][key.value] = read(statement.value)
        else:
            error(target, 'invalid assignment target')

    mode = variables.get('mode')
    if not isinstance(mode, dict) or not all(type(key) is str for key in mode):
        raise ModeError(f'{filename}: expected a mode dictionary with string keys')
    if switch is not None:
        if not linked: error(tree, 'expected wild_switching reference inside mode')
        mode['wild_switching'] = switch
    return mode


def read_mode(path, *, allowed_updates=()):
    """Read a bounded UTF-8 file, with or without a byte order mark."""
    with open(path, 'rb') as f:
        data = f.read(MAX_BYTES+1)
    if len(data) > MAX_BYTES: raise ModeError(f'{path}: file too large')
    try:
        source = data.decode('utf-8-sig')
    except UnicodeDecodeError as exc:
        raise ModeError(f'{path}: expected UTF-8 text') from exc
    return parse_mode(source, str(path), allowed_updates=allowed_updates)


def import_file(path, *, allowed_updates=()):
    """Compatibility wrapper for main.import_file(path).mode."""
    return SimpleNamespace(mode=read_mode(path, allowed_updates=allowed_updates))
