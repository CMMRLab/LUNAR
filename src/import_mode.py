"""Read LUNAR mode settings as data. Never import a selected Python file.

Use module = import_file(path) for existing GUIs or mode = read_mode(path).
Only plain assignments, data literals, prior names, simple interpolation
and mode['key'] overrides. Optional restricted wild_switching rules. Python 3.8 or newer.
"""
import ast
import copy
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


def parse_mode(source, filename='<mode>', *, allowed_updates=(), allow_cases=False):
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
    # Optional XRD case lists. No user function is compiled or imported.
    def case_list(fn):
        a = fn.args
        if (a.args or a.posonlyargs or a.kwonlyargs or a.vararg or a.kwarg
                or fn.decorator_list or fn.returns or getattr(fn, 'type_params', [])):
            error(fn, 'expected plain mode_switching() without arguments')
        body = list(fn.body)
        if ast.get_docstring(fn) is not None: body.pop(0)
        if not body or not isinstance(body[-1], ast.Return) or body[-1].value is None:
            error(fn, 'expected a final return of case dictionaries')

        # Reuse the bounded data reader with a separate, function-local scope.
        # No names or objects from the calling application are available here.
        nonlocal variables
        outer = variables
        variables = {}
        try:
            for stmt in body[:-1]:
                if not isinstance(stmt, ast.Assign) or len(stmt.targets) != 1:
                    error(stmt, 'only local assignments are permitted in mode_switching')
                target, expr = stmt.targets[0], stmt.value
                if (isinstance(expr, ast.Call) and isinstance(expr.func, ast.Attribute)
                        and expr.func.attr == 'copy'):
                    receiver = expr.func.value
                    if (expr.args or expr.keywords or not isinstance(receiver, ast.Name)
                            or type(variables.get(receiver.id)) is not dict):
                        error(expr, 'expected a local dictionary followed by .copy()')
                    # Never dispatch the method named in the file.
                    value = copy_value(expr, variables[receiver.id], 0)
                else:
                    value = read(expr)
                if isinstance(target, ast.Name) and not target.id.startswith('__'):
                    if target.id in reserved: error(target, 'reserved callback name')
                    variables[target.id] = value
                elif isinstance(target, ast.Subscript) and isinstance(target.value, ast.Name):
                    data = variables.get(target.value.id)
                    key = target.slice
                    if hasattr(ast, 'Index') and isinstance(key, ast.Index): key = key.value
                    if (type(data) is not dict or not isinstance(key, ast.Constant)
                            or type(key.value) is not str or key.value not in data
                            or key.value in reserved):
                        error(target, 'expected an existing local dictionary key')
                    data[key.value] = value
                else:
                    error(target, 'invalid case assignment')
            cases = read(body[-1].value)
            full = 'mode' in variables
            template = variables.get('mode')
        finally:
            variables = outer

        if type(cases) not in (list, tuple) or not 1 <= len(cases) <= 100:
            error(fn, 'expected 1 to 100 cases')
        if full and (type(template) is not dict or not
                     {'xrdfile', 'steps', 'peaks', 'file_reader', 'parent_directory'} <= template.keys()):
            error(fn, 'local mode must be a complete XRD configuration')
        for case in cases:
            if type(case) is not dict or any(type(k) is not str or k in reserved for k in case):
                error(fn, 'expected plain case dictionaries without callback keys')
            if full and case.keys() != template.keys():
                error(fn, 'complete cases must have the same keys as the local mode')
            if not full and not case.keys() <= allowed:
                error(fn, 'case overrides must use approved settings')
        return cases, full

    functions = {}
    linked = set()
    reserved = ('wild_switching', 'mode_switching')
    for statement in tree.body:
        if isinstance(statement, ast.FunctionDef):
            name = statement.name
            if not allowed or name in functions:
                error(statement, 'switching disabled or duplicate function')
            if name == 'mode_switching' and allow_cases:
                overrides, full_cases = case_list(statement)

                def mode_switching(base=None):
                    current = mode if base is None else base
                    result = []
                    for changes in overrides:
                        if full_cases:
                            # The case supplies its own settings. Only the file-level
                            # wildcard rule is inherited. Never recurse into case generation.
                            case = copy.deepcopy(changes)
                            if current.get('wild_switching') is not None:
                                case['wild_switching'] = current['wild_switching']
                            result.append(case)
                            continue
                        if not changes.keys() <= current.keys():
                            error(fn_cases, 'case cannot introduce new mode keys')
                        case = copy.deepcopy({k:v for k,v in current.items() if k != 'mode_switching'})
                        case.update(copy.deepcopy(changes))
                        result.append(case)
                    return result

                fn_cases = statement
                mode_switching.full_cases = full_cases
                mode_switching.case_count = len(overrides)
                callback = mode_switching
            elif name == 'wild_switching':
                callback = _make_switch(statement, allowed, error)
            else:
                error(statement, 'unsupported mode function ' + name)
            callback.mode_source = ast.get_source_segment(source, statement)
            functions[name] = callback
            continue
        if (isinstance(statement, ast.Expr) and isinstance(statement.value, ast.Constant)
                and isinstance(statement.value.value, str)):
            continue  # Documentation
        if not isinstance(statement, ast.Assign) or len(statement.targets) != 1:
            error(statement, 'expected a single assignment')
        target = statement.targets[0]
        if isinstance(target, ast.Name) and not target.id.startswith('__'):
            if target.id in reserved: error(target, 'reserved function name')
            if target.id == 'mode':
                linked = set()
                data = statement.value
                if isinstance(data, ast.Dict):
                    for i, item in enumerate(data.values):
                        if isinstance(item, ast.Name) and item.id in reserved:
                            key = data.keys[i]
                            if (item.id not in functions or not isinstance(key, ast.Constant)
                                    or key.value != item.id):
                                error(item, 'expected matching declared rule')
                            data.values[i] = ast.copy_location(ast.Constant(value=None), item)
                            linked.add(item.id)
            variables[target.id] = read(statement.value)
        elif (isinstance(target, ast.Subscript) and isinstance(target.value, ast.Name)
              and target.value.id == 'mode' and isinstance(variables.get('mode'), dict)):
            key = target.slice
            if hasattr(ast, 'Index') and isinstance(key, ast.Index): key = key.value
            if not isinstance(key, ast.Constant) or type(key.value) is not str:
                error(target, 'mode override requires a literal string key')
            if key.value in reserved: error(key, 'reserved function key')
            variables['mode'][key.value] = read(statement.value)
        else:
            error(target, 'invalid assignment target')

    mode = variables.get('mode')
    if not isinstance(mode, dict) or not all(type(key) is str for key in mode):
        raise ModeError(f'{filename}: expected a mode dictionary with string keys')
    if functions.keys() != linked:
        error(tree, 'reference each callback in the final mode dictionary')
    for name in reserved:
        if mode.get(name) is not None:
            error(tree, 'expected a declared function for ' + name)
    if 'mode_switching' in functions and not full_cases and any(not c.keys() <= mode.keys() for c in overrides):
        error(fn_cases, 'case cannot introduce new mode keys')
    mode.update(functions)
    return mode


def read_mode(path, *, allowed_updates=(), allow_cases=False):
    """Read a bounded UTF-8 file, with or without a byte order mark."""
    with open(path, 'rb') as f:
        data = f.read(MAX_BYTES+1)
    if len(data) > MAX_BYTES: raise ModeError(f'{path}: file too large')
    try:
        source = data.decode('utf-8-sig')
    except UnicodeDecodeError as exc:
        raise ModeError(f'{path}: expected UTF-8 text') from exc
    return parse_mode(source, str(path), allowed_updates=allowed_updates, allow_cases=allow_cases)


def import_file(path, *, allowed_updates=(), allow_cases=False):
    """Compatibility wrapper for main.import_file(path).mode."""
    return SimpleNamespace(mode=read_mode(path, allowed_updates=allowed_updates, allow_cases=allow_cases))
