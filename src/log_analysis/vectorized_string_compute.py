# -*- coding: utf-8 -*-
"""
@author: Josh Kemppainen
Revision 1.1
December 21, 2026
Michigan Technological University
1400 Townsend Dr.
Houghton, MI 49931

    *********************************************************
    * Requirements:                                         *
    *   python numpy module:                                *
    *    - pip3 install numpy (if pip manager is installed) *
    *********************************************************

Revision 1.1 - restricted vectorized expression parser
"""
import numpy as np
import math
import ast
import re




def thermo_data(data, compute_string):
    """Compute a numeric scalar or a 1-D list and return (result, message).

    Examples: ${A} + ${B}/2, np.gradient(${Volume}, ${Temp}),
    np.linspace(0, 1, num=len(${A}), endpoint=False).

    Supported generators use scalar bounds. np.linespace aliases np.linspace.
    np.linspace, np.logspace and np.geomspace accept num and endpoint.
    np.arange and range take start/stop/step or just stop. np.ones, np.zeros
    and np.full accept a single integer length and (for full) a fill value.
    Use np.diff(x, n=1), np.round(x, decimals=0), np.gradient(x[, spacing]),
    np.where(condition, a, b), np.clip(x, lo, hi) or the tables below.
    Bare abs, sum, min, max, len, range and reversed are also available.
    No arbitrary Python calls, slicing, output buffers or dtype keywords.
    Check for a message starting with ERROR before consuming the result.

    Only the functions and argument forms below are supported. Column
    values should be real numeric lists, tuples or one-dimensional arrays.
    As in the original module, NaNs become zeros, infinities are retained,
    and errors return zeros matching the longest input column (default 1).
    """
    max_points = 1000000
    max_work = 32000000
    max_chars = 4096
    max_nodes = 256
    nzeros = 1
    work = 0
    columns = {}
    names = {}

    # Only expose numeric operations with fixed argument counts. In particular,
    # never pass through arbitrary NumPy keywords, output buffers or dtypes.
    unary = {
        'abs': np.abs, 'absolute': np.absolute, 'sqrt': np.sqrt,
        'cbrt': np.cbrt, 'square': np.square, 'sign': np.sign,
        'exp': np.exp, 'expm1': np.expm1, 'log': np.log,
        'log10': np.log10, 'log2': np.log2, 'log1p': np.log1p,
        'sin': np.sin, 'cos': np.cos, 'tan': np.tan,
        'arcsin': np.arcsin, 'arccos': np.arccos, 'arctan': np.arctan,
        'sinh': np.sinh, 'cosh': np.cosh, 'tanh': np.tanh,
        'degrees': np.degrees, 'radians': np.radians,
        'deg2rad': np.deg2rad, 'rad2deg': np.rad2deg,
        'floor': np.floor, 'ceil': np.ceil, 'rint': np.rint,
        'min': np.min, 'max': np.max, 'sum': np.sum, 'prod': np.prod,
        'mean': np.mean, 'average': np.average, 'median': np.median,
        'std': np.std, 'var': np.var, 'ptp': np.ptp,
        'nanmean': np.nanmean, 'nanmin': np.nanmin, 'nanmax': np.nanmax,
        'nansum': np.nansum, 'nanstd': np.nanstd,
        'cumsum': np.cumsum, 'cumprod': np.cumprod,
        'isfinite': np.isfinite, 'isnan': np.isnan, 'isinf': np.isinf,
        'flip': np.flip, 'sort': np.sort, 'size': np.size
    }
    binary = {
        'minimum': np.minimum, 'maximum': np.maximum, 'power': np.power,
        'arctan2': np.arctan2, 'hypot': np.hypot, 'mod': np.mod,
        'add': np.add, 'subtract': np.subtract, 'multiply': np.multiply,
        'divide': np.divide, 'true_divide': np.true_divide
    }
    operators = {
        ast.Add: np.add, ast.Sub: np.subtract, ast.Mult: np.multiply,
        ast.Div: np.divide, ast.FloorDiv: np.floor_divide,
        ast.Mod: np.mod, ast.Pow: np.power, ast.BitAnd: np.bitwise_and,
        ast.BitOr: np.bitwise_or, ast.Lt: np.less, ast.LtE: np.less_equal,
        ast.Gt: np.greater, ast.GtE: np.greater_equal,
        ast.Eq: np.equal, ast.NotEq: np.not_equal
    }
    constants = {'pi': np.pi, 'e': np.e, 'nan': np.nan, 'inf': np.inf}

    def reserve(size):
        nonlocal work
        if not 0 <= size <= max_points:
            raise ValueError('Array size must be between 0 and {}'.format(max_points))
        work += size
        if work > max_work:
            raise ValueError('Expression exceeds the array processing limit')

    def integer(value):
        if type(value) is int or isinstance(value, np.integer):
            return int(value)
        raise ValueError('Expected an integer argument')

    def scalar(value):
        if not np.isscalar(value) or not math.isfinite(value):
            raise ValueError('Expected a finite scalar argument')
        return value.item() if isinstance(value, np.generic) else value

    def placeholder(match):
        key = match.group(1)
        if key not in data:
            raise ValueError('{} is not in the compute dictionary'.format(key))
        name = '_column{}'.format(len(names))
        names[name] = key
        return ' ' + name + ' '

    def column(key):
        if key not in columns:
            raw = data[key]
            if not isinstance(raw, (tuple, list, np.ndarray)):
                raise ValueError('Expected a numeric column for {}'.format(key))
            reserve(len(raw))
            arr = np.asarray(raw)
            if arr.ndim != 1 or arr.dtype.kind not in 'biuf':
                raise ValueError('Expected a real 1-D column for {}'.format(key))
            columns[key] = arr
        return columns[key]

    def sequence(name, start, stop, num=50, endpoint=True):
        start, stop = scalar(start), scalar(stop)
        count = integer(num)
        if type(endpoint) is not bool:
            raise ValueError('endpoint must be True or False')
        reserve(count)
        functions = {'linspace': np.linspace, 'linespace': np.linspace,
                     'logspace': np.logspace, 'geomspace': np.geomspace}
        return functions[name](start, stop, num=count, endpoint=endpoint)

    def progression(name, start=0, stop=None, step=1):
        if stop is None:
            start, stop = 0, start
        convert = integer if name == 'range' else scalar
        start, stop, step = map(convert, (start, stop, step))
        if step == 0:
            raise ValueError('Step cannot be zero')
        count = max(0, math.ceil((stop - start)/step))
        if all(type(x) is int for x in (start, stop, step)):
            count = len(range(start, stop, step))
        reserve(count)
        return np.arange(start, stop, step)

    def call(node):
        func = node.func
        bare = isinstance(func, ast.Name)
        if bare and func.id in ('abs', 'sum', 'min', 'max', 'len', 'range', 'reversed'):
            name = func.id
        elif (isinstance(func, ast.Attribute) and isinstance(func.value, ast.Name)
              and func.value.id == 'np' and not func.attr.startswith('_')):
            name = func.attr
        else:
            raise ValueError('Unsupported function call')

        args = [visit(arg) for arg in node.args]
        kwargs = {}
        for kw in node.keywords:
            if kw.arg is None or kw.arg in kwargs:
                raise ValueError('Invalid keyword argument')
            kwargs[kw.arg] = visit(kw.value)
        if name in ('linspace', 'linespace', 'logspace', 'geomspace'):
            return sequence(name, *args, **kwargs)
        if name == 'arange' or (bare and name == 'range'):
            if not args and 'stop' not in kwargs:
                raise ValueError('Missing stop argument')
            return progression(name, *args, **kwargs)
        if not kwargs and name in ('ones', 'zeros', 'full'):
            if len(args) != (2 if name == 'full' else 1):
                raise ValueError('Invalid arguments for np.' + name)
            size = integer(args[0])
            reserve(size)
            if name == 'full':
                return np.full(size, scalar(args[1]))
            return np.ones(size) if name == 'ones' else np.zeros(size)
        reserve(max([np.size(arg) for arg in args] or [1]))
        if name in ('round', 'around', 'diff') and 1 <= len(args) <= 2:
            option = 'n' if name == 'diff' else 'decimals'
            if len(args) == 2 and not kwargs:
                n = integer(args[1])
            elif len(args) == 1 and set(kwargs) <= {option}:
                n = integer(kwargs.get(option, 1 if name == 'diff' else 0))
            else:
                raise ValueError('Invalid arguments to np.' + name)
            if name == 'diff' and 0 <= n <= 16:
                return np.diff(args[0], n=n)
            if name != 'diff' and -308 <= n <= 308:
                return np.round(args[0], decimals=n)
            raise ValueError('Argument out of range for np.' + name)
        if kwargs:
            raise ValueError('Unsupported keyword for ' + name)
        if bare and name == 'len' and len(args) == 1:
            return len(args[0])
        if bare and name == 'reversed' and len(args) == 1:
            return np.flip(args[0])
        if name in unary and len(args) == 1:
            return unary[name](args[0])
        if name in binary and len(args) == 2:
            return binary[name](*args)
        if name == 'gradient' and len(args) in (1, 2):
            return np.gradient(*args)
        if name == 'where' and len(args) == 3:
            return np.where(*args)
        if name == 'clip' and len(args) == 3:
            return np.clip(*args)
        raise ValueError('Unsupported function or argument count for ' + name)

    def visit(node):
        if isinstance(node, ast.Name) and node.id in names:
            return column(names[node.id])
        if (isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name)
                and node.value.id == 'np' and node.attr in constants):
            return constants[node.attr]
        if isinstance(node, ast.Constant) or type(node).__name__ in ('Num', 'NameConstant'):
            value = ast.literal_eval(node)
            if type(value) in (int, bool) and abs(value) <= 2**63-1:
                return value
            if type(value) is float and math.isfinite(value):
                return value
        if isinstance(node, ast.Call):
            return call(node)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = visit(node.operand)
            reserve(np.size(value))
            return np.negative(value) if isinstance(node.op, ast.USub) else np.positive(value)
        if isinstance(node, ast.BinOp):
            op, left, right = type(node.op), node.left, node.right
        elif isinstance(node, ast.Compare) and len(node.ops) == 1:
            op, left, right = type(node.ops[0]), node.left, node.comparators[0]
        else:
            raise ValueError('Unsupported expression: ' + type(node).__name__)
        if op not in operators:
            raise ValueError('Unsupported operator')
        a, b = visit(left), visit(right)
        reserve(max(np.size(a), np.size(b)))
        if op is ast.Pow and np.isscalar(b) and b < 0 and np.isscalar(a):
            return np.float_power(a, b)
        return operators[op](a, b)

    try:
        nzeros = min(max_points, max((len(v) for v in data.values()
                     if isinstance(v, (list, tuple, np.ndarray)) and
                     (not isinstance(v, np.ndarray) or v.ndim)), default=1))
        if not isinstance(compute_string, str) or len(compute_string) > max_chars:
            raise ValueError('Expected a formula of at most {} characters'.format(max_chars))
        expr = re.sub(r'\$\{([^{}]+)\}', placeholder, compute_string).strip()
        if '#' in expr or not expr.isascii() or expr.count('(') > 128:
            raise ValueError('Invalid formula or excessive nesting')
        tree = ast.parse(expr, mode='eval')
        if sum(1 for _ in ast.walk(tree)) > max_nodes:
            raise ValueError('Formula is too complex')
        with np.errstate(divide='ignore', invalid='ignore'):
            result = np.asarray(visit(tree.body))
            if result.ndim > 1 or result.dtype.kind not in 'biuf':
                raise ValueError('Expected a real scalar or 1-D result')
            new_data = np.where(np.isnan(result), 0, result).tolist()
        return new_data, '"{}" was successfully evaluated.\n'.format(compute_string)
    except (ValueError, SyntaxError, TypeError, ArithmeticError, IndexError,
            KeyError, RuntimeError) as error:
        return [0]*nzeros, 'ERROR could not evaluate compute: {}\n'.format(error)


if __name__ == '__main__':
    # Run with python vectorized_string_compute_safe.py or add -v for each case.
    # Only the production parser receives formula text. Reference results
    # are computed independently with ordinary Python and NumPy calls.
    import unittest
    from unittest.mock import patch
    from contextlib import ExitStack

    x = np.array([-0.8, 0.25, -0.5, 0.0, 0.9])
    y = np.array([1.0, 2.0, 3.0, 2.0, 1.0])
    z = np.array([0.5, 1.5, 2.25, 3.5, 4.0])
    missing = np.array([1.0, np.nan, -2.0, np.nan, 5.0])
    special = np.array([0.0, np.nan, np.inf, -np.inf, 2.0])
    temp = np.array([300., 320., 355., 400., 450.])
    volume = 1000. + 0.4*temp
    data = {'X': x.tolist(), 'Y': tuple(y), 'Z': z, 'missing': missing,
            'special': special, 'Temp': temp, 'Volume': volume,
            'c_stress[1]': x, 'P-xx': y, 'a b': z, "O'Brien": x}

    class TestThermoData(unittest.TestCase):
        def setUp(self):
            self.original = {key: np.array(value, copy=True) for key, value in data.items()}

        def tearDown(self):
            self.assertEqual(set(self.original), set(data))
            for key, before in self.original.items():
                np.testing.assert_array_equal(data[key], before, err_msg=key)

        def check_result(self, expression, expected, inputs):
            actual, message = thermo_data(inputs, expression)
            self.assertIn('successfully evaluated', message, (expression, message))
            expected = np.asarray(expected)
            self.assertEqual(np.shape(actual), expected.shape, expression)
            if expected.ndim:
                self.assertIsInstance(actual, list)
            else:
                self.assertTrue(np.isscalar(actual))
            np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-12,
                                       equal_nan=False, err_msg=expression)

        def check_error(self, expression, inputs, length):
            actual, message = thermo_data(inputs, expression)
            self.assertTrue(message.startswith('ERROR'), (expression, message))
            self.assertNotIn('Traceback', message)
            self.assertEqual(actual, [0]*length, expression)

        def test_security_inert_canary(self):
            # Even a callable returning an ordinary number must never run.
            # Mocks replace the named functions for the duration of this test.
            with ExitStack() as stack:
                guards = []
                for name in ('load', 'save', 'savetxt', 'loadtxt', 'fromfile',
                             'genfromtxt', 'savez', 'frombuffer'):
                    guard = stack.enter_context(patch.object(np, name, return_value=42))
                    guards.append(guard)
                    self.check_error('np.' + name + '(0)', data, 5)
                canary = stack.enter_context(patch.object(np, 'test_canary',
                                                          create=True, return_value=42))
                self.check_error('np.test_canary(1)', data, 5)
                self.check_error('np.sqrt(np.test_canary(1))', data, 5)
                self.check_error('${X} + np.test_canary(1)', data, 5)
                for guard in guards + [canary]:
                    guard.assert_not_called()

        def test_security_no_dynamic_execution(self):
            with patch('builtins.eval', return_value=0) as evaluator, \
                    patch('builtins.exec', return_value=None) as executor:
                result, message = thermo_data(data, 'np.sqrt(${Y})')
                evaluator.assert_not_called()
                executor.assert_not_called()
            self.assertIn('successfully evaluated', message)
            np.testing.assert_allclose(result, np.sqrt(y))

        def test_limits_reject_before_allocation(self):
            for name, args in [('zeros', '1000001'), ('ones', '1000001'),
                               ('full', '1000001, 3'), ('linspace', '0, 1, 1000001'),
                               ('arange', '1000001')]:
                with self.subTest(name=name), patch.object(np, name) as constructor:
                    self.check_error('np.' + name + '(' + args + ')', data, 5)
                    constructor.assert_not_called()

    # Give each formula its own unittest entry, so -v identifies every failure.
    def register(label, test, description):
        name = 'test_' + label
        if hasattr(TestThermoData, name):
            raise ValueError('Duplicate test ' + name)
        test.__doc__ = description
        setattr(TestThermoData, name, test)

    def valid(label, expression, expected, inputs=data):
        def test(self):
            self.check_result(expression, expected, inputs)
        register(label, test, expression)

    def invalid(label, expression, inputs=data, length=5):
        def test(self):
            self.check_error(expression, inputs, length)
        register(label, test, 'Reject ' + repr(expression)[:100])

    # Keep this list independent of the production dispatch tables.
    unary_groups = [
        ('X', x, 'abs absolute cbrt square sign exp expm1 sin cos tan arcsin '
         'arccos arctan sinh cosh tanh degrees radians deg2rad rad2deg floor '
         'ceil rint min max sum prod mean average median std var ptp cumsum '
         'cumprod flip sort size'),
        ('Z', z, 'sqrt log log10 log2 log1p'),
        ('missing', missing, 'nanmean nanmin nanmax nansum nanstd'),
        ('special', special, 'isfinite isnan isinf')
    ]
    for column_name, array, functions in unary_groups:
        for name in functions.split():
            valid('unary_' + name, 'np.' + name + '(${' + column_name + '})',
                  getattr(np, name)(array))

    for name in ('minimum maximum power arctan2 hypot mod add subtract '
                 'multiply divide true_divide').split():
        reference = getattr(np, name)
        valid('binary_' + name, 'np.' + name + '(${X}, ${Y})', reference(x, y))
        valid('broadcast_' + name, 'np.' + name + '(${X}, 2)', reference(x, 2))

    for name in ('linspace', 'linespace', 'logspace', 'geomspace'):
        reference = np.linspace if name == 'linespace' else getattr(np, name)
        valid(name + '_default', 'np.' + name + '(1, 3)', reference(1, 3))
        valid(name + '_positional', 'np.' + name + '(3, 1, 7)', reference(3, 1, 7))
        valid(name + '_keywords', 'np.' + name + '(start=1, stop=3, num=len(${X}), endpoint=False)',
              reference(1, 3, num=5, endpoint=False))
        valid(name + '_empty', 'np.' + name + '(1, 3, 0)', [])
        valid(name + '_single', 'np.' + name + '(1, 3, 1)', reference(1, 3, 1))

    for args in [(5,), (2, 6), (1, 10, 2), (9, -1, -2), (0,)]:
        text = ', '.join(map(str, args))
        for name in ('range', 'np.arange'):
            valid(name.replace('.', '_') + '_' + str(len(args)) + '_' + str(args[0]),
                  name + '(' + text + ')', list(range(*args)))

    cases = [
        ('arange_float', 'np.arange(0, 1, 0.25)', np.arange(0, 1, 0.25)),
        ('arange_keywords', 'np.arange(start=2, stop=5, step=0.5)', np.arange(2, 5, .5)),
        ('zeros', 'np.zeros(5)', np.zeros(5)),
        ('ones', 'np.ones(len(${Y}))', np.ones(5)),
        ('full', 'np.full(5, -1.5)', np.full(5, -1.5)),
        ('round', 'np.round(${Z})', np.round(z)),
        ('around', 'np.around(${Z}, 1)', np.around(z, 1)),
        ('decimals', 'np.round(${Z}, decimals=1)', np.round(z, 1)),
        ('diff', 'np.diff(${X})', np.diff(x)),
        ('diff_n', 'np.diff(${X}, n=2)', np.diff(x, n=2)),
        ('diff_zero', 'np.diff(${X}, 0)', x),
        ('gradient', 'np.gradient(${X})', np.gradient(x)),
        ('gradient_dx', 'np.gradient(${X}, 0.5)', np.gradient(x, .5)),
        ('gradient_array', 'np.gradient(${Volume}, ${Temp})', np.gradient(volume, temp)),
        ('where', 'np.where(${X} < 0, ${Y}, ${Z})', np.where(x < 0, y, z)),
        ('clip', 'np.clip(${X}, -0.4, 0.3)', np.clip(x, -.4, .3)),
        ('pi', 'np.pi', np.pi), ('e', 'np.e', np.e),
        ('nan', 'np.nan', 0), ('inf', 'np.inf', np.inf),
        ('negative_inf', '-np.inf', -np.inf),
        ('special_values', '${special}', [0, 0, np.inf, -np.inf, 2]),
        ('zero_division', '1 / ${X}', [-1.25, 4, -2, np.inf, 1/0.9]),
        ('zero_over_zero', '${X}/${X}', [1, 1, 1, 0, 1]),
        ('negative_root', 'np.sqrt(${X})', np.sqrt(np.maximum(x, 0))),
        ('bare_abs', 'abs(${X})', abs(x)), ('bare_len', 'len(${X})', len(x)),
        ('bare_min', 'min(${X})', min(x)), ('bare_max', 'max(${X})', max(x)),
        ('bare_sum', 'sum(${X})', sum(x)), ('reverse', 'reversed(${X})', x[::-1]),
        ('positive', '+${Z}', z), ('negative', '-${Z}', -z),
        ('neg_power', '10**-3', .001), ('precedence', '-2**2+3*4', 8),
        ('and', '(${X}>0) & (${Y}==2)', (x>0) & (y==2)),
        ('or', '(${X}<0) | (${Y}==1)', (x<0) | (y==1)),
        ('columns', " ${c_stress[1]} + ${P-xx} - ${a b} + ${O'Brien} ", x+y-z+x),
        ('md_pressure', '(${X}+${Y}+${Z})*1.01325e-4/3', (x+y+z)*1.01325e-4/3),
        ('md_cte', 'np.gradient(${Volume},${Temp})/(3*${Volume})', .4/(3*volume)),
        ('md_box', '${Volume}**(1/3)', np.cbrt(volume)),
        ('md_norm', 'np.sqrt(${X}**2+${Y}**2+${Z}**2)', np.sqrt(x*x+y*y+z*z)),
        ('nested', 'np.sin(np.linspace(0,np.pi,len(${Temp})))', np.sin(np.linspace(0,np.pi,5))),
        ('nested_reduction', 'np.linspace(min(${X}),max(${X}),5)', np.linspace(min(x),max(x),5))
    ]
    for label, formula, expected in cases:
        valid(label, formula, expected)
    valid('empty_data', 'np.arange(3)', [0, 1, 2], {})
    valid('empty_column', '${X} + 1', [], {'X': []})
    for label, symbol, expected in [
            ('add', '+', x+y), ('subtract', '-', x-y), ('multiply', '*', x*y),
            ('divide', '/', x/y), ('floor', '//', x//y), ('mod', '%', x%y),
            ('power', '**', x**y), ('lt', '<', x<y), ('le', '<=', x<=y),
            ('gt', '>', x>y), ('ge', '>=', x>=y), ('eq', '==', x==y),
            ('ne', '!=', x!=y)]:
        valid('operator_' + label, '${X} ' + symbol + ' ${Y}', expected)

    # Inert expressions only. These strings are passed solely to thermo_data.
    # No shell commands, external connections or real file operations.
    rejected = {
        'security': [
            'import math', 'from math import sqrt', 'eval("1")', 'exec("pass")',
            '__import__("math")', 'open()', 'globals()', 'locals()', 'vars()',
            'getattr(np, "sqrt")', 'setattr(np, "test_canary", 0)', 'dir(np)',
            'np.__dict__', 'np.__name__', 'np.random.random(2)', 'np.linalg.norm(${X})',
            'np.sqrt.__name__', '${X}.shape', '${X}.tolist()', '${X}.copy()',
            '${X}[0]', '${X}[:2]', 'np["sqrt"]', '(lambda: 1)()',
            '[i for i in range(3)]', '(i for i in range(3))', '{1: 2}',
            'x = 2', '1; 2', '1 # ignored text', '1 if True else 2',
            'np.sqrt(${Y}, out=${Z})', 'np.add(${X}, ${Y}, ${Z})',
            'np.ones(3, dtype=int)', 'np.linspace(0,1,3,retstep=True)',
            'np.mean(${Y}, axis=0)', 'np.sqrt(*${Y})', 'np.sqrt(**kwargs)',
            'np.unknown_function(1)', 'unknown(0)', 'np.sqrt', 'np', 'True and False'
        ],
        'syntax': [
            None, 42, '', ' ', '${}', '${unknown}', '${X', 'X}', '1 +',
            'np.sqrt(', 'np.mean()', 'np.mean(${X}, 0)', 'np.where(1, 2)',
            'np.gradient()', 'np.clip(1)', 'np.linspace(0)', 'np.arange()',
            'np.zeros()', 'np.full(3)', 'np.ones(2.5)', 'np.diff(${X}, -1)',
            'np.round(${X}, 2, decimals=2)', 'np.linspace(0,1,endpoint=1)',
            'np.linspace(0,1,num=2,num=3)', 'np.linspace(${X},1,3)',
            'np.arange(0,5,0)', 'range(0,2,0)', 'range(1.5)', 'range(True)',
            'np.ones(2)+np.ones(3)', 'np.gradient(np.ones(1))',
            '0 < ${X} < 1', '1 << 3', '2 @ 3', '1j', '"text"', '[1, 2]'
        ],
        'limits': [
            '1' * 4097, '1+' * 100 + '1', '('*129 + '1' + ')'*129,
            'range(1000001)', 'np.ones(-1)', 'np.linspace(0,1,-1)',
            'np.linespace(0,1,1000001)', 'np.logspace(0,1,1000001)',
            'np.geomspace(1,2,1000001)', 'np.diff(${X},17)',
            'np.round(${X},309)', 'np.arange(0,1,0.0000001)', 'np.full(2,np.inf)'
        ]
    }
    for group, formulas in rejected.items():
        for index, formula in enumerate(formulas, 1):
            invalid('{}_{:03d}'.format(group, index), formula)
    invalid('unknown_no_columns', '${missing}', {}, 1)
    invalid('unknown_longest_column', '${missing}', {'X':[1], 'Y':[1,2,3]}, 3)
    invalid('text_column', '${X}', {'X':['a','b']}, 2)
    invalid('multidimensional', '${X}', {'X':[[1,2],[3,4]]}, 2)
    invalid('object_column', '${X}', {'X':np.array([1,2], dtype=object)}, 2)

    unittest.main()
    
    # JDK - normal testing
    data = {'x': [0, 1, 2, 3]}
    y, message = thermo_data(data, '1 / ${x}')
    print(y)
    print(message)
    
    
    y, message = thermo_data(data, 'np.linspace(min(${x}), max(${x}), len(${x}))') 
    print(y)
    print(message)
