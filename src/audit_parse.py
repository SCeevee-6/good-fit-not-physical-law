"""Turn SRBench ground-truth model strings into sympy expressions (protocol AU).

This follows SRBench's own parser, `clean_pred_model` in experiment/symbolic_utils.py of cavalab/srbench:
the same placeholder renaming, operator rewriting and MRGP handling. Changes:
  1. no `round_floats` (it rounds every constant to 3 significant digits and sets |c| < 1e-4 to 0) and
     no `simplify`, so the audited model is the published one, not a rounded copy;
  2. log10 is log base 10 (SRBench maps PLOG10 to the natural log);
  3. `protect`: every log and every non-integer power takes the absolute value of its argument, as the
     protected primitives of most of the methods do. This can only remove violations;
  4. GP-GOMEA and SBP-GP operators written without spaces are split before the placeholders are renamed,
     and SBP-GP's analytic quotient 'aq' is a / sqrt(1 + b^2), not plain division.
A parsed model enters the audit only if it reproduces the truth on the data box (R^2 >= 0.999), so a parse
that changed the model's meaning would drop out rather than produce a false violation.
"""
import ast
import re
import sympy as sp
from sympy.parsing.sympy_parser import parse_expr


def _sub(x, y):
    return sp.Add(x, -y)


def _div(x, y):
    return sp.Mul(x, 1 / y)


def _square(x):
    return sp.Pow(x, 2)


def _cube(x):
    return sp.Pow(x, 3)


def _quart(x):
    return sp.Pow(x, 4)


def _plog(x, base=None):
    # protected log, as in SRBench's PLOG for negative constants and in the methods' own primitives
    return sp.log(sp.Abs(x)) if base is None else sp.log(sp.Abs(x)) / sp.log(base)


def _plog10(x):
    return sp.log(sp.Abs(x)) / sp.log(10)


def _psqrt(x):
    return sp.sqrt(sp.Abs(x))


def _aq(a, b):
    """Analytic quotient a / sqrt(1 + b^2) (GP-GOMEA / SBP-GP 'aq')."""
    return a / sp.sqrt(1 + b ** 2)


FUNCS = {'AQ': _aq, 'add': sp.Add, 'mul': sp.Mul, 'max': sp.Max, 'min': sp.Min, 'sub': _sub, 'div': _div,
         'square': _square, 'cube': _cube, 'quart': _quart, 'PLOG': _plog, 'PLOG10': _plog10, 'PSQRT': _psqrt}


# ---------------------------------------------------------------- MRGP (copied from SRBench) ------------------
def _add_commas(model):
    return ''.join([m + ',' if not m.endswith('(') else m for m in model.split()])[:-1]


def _decompose_mrgp(model_str):
    pat = r'[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?\*'
    betas = [float(b[0]) for b in re.findall(pat, model_str)]
    return betas, re.sub(pattern=pat, repl='', string=model_str)


def _print_model(node):
    if hasattr(node, 'func'):
        s = node.func.id + '('
    elif hasattr(node, 'id'):
        return node.id
    else:
        raise ValueError('unexpected MRGP node')
    if hasattr(node, 'args'):
        s += ','.join(_print_model(a) for a in node.args) + ')'
    return s


def _add_betas(node, betas):
    beta = betas.pop(0)
    if float(beta) > 0:
        s, i = str(beta) + '*' + _print_model(node), 1
    else:
        s, i = '', 0
    if hasattr(node, 'args'):
        for a in node.args:
            sub = _add_betas(a, betas)
            if sub != '':
                s += '+' if i != 0 else ''
                s += sub
                i += 1
    return s


# ---------------------------------------------------------------- the parser --------------------------------
def clean_model_string(model_str, features, est_name):
    """SRBench's string rewriting (placeholders, operators). Returns (string, is_mrgp, betas)."""
    mrgp = 'MRGP' in est_name
    s = model_str.strip()
    betas = None
    if mrgp:
        s = s.replace('+', 'add')
        s = _add_commas(s)
        betas, s = _decompose_mrgp(s)
    # GP-GOMEA and SBP-GP write binary operators without spaces ("x0aqx2", "x0p/9.06"), which hides the
    # placeholders from the word-boundary pattern below; split them first. 'aq' (analytic quotient) becomes
    # '@' and is turned into AQ(a, b) after the rewriting (SRBench replaces it by plain division).
    if not mrgp:
        s = s.replace('aq', ' @ ').replace('p/', ' / ')
    pat = r'\b(?:x_|X_|x|X)(\d+)\b'
    tokens = {m.group(0) for m in re.finditer(pat, s)}
    fnames = {str(f) for f in features}
    off = int(any(n in est_name.lower() for n in ['mrgp', 'operon', 'dsr']))

    def fname(i):
        j = i - off
        return str(features[j]) if 0 <= j < len(features) else None

    if not tokens.issubset(fnames):
        s = re.sub(pat, lambda m: fname(int(m.group(1))) or m.group(0), s)
    s = re.sub(r'x\[:,\s*(\d+)\s*\]', lambda m: fname(int(m.group(1))) or m.group(0), s)
    s = re.sub(r'x\[\s*(\d+)\s*\]', lambda m: fname(int(m.group(1))) or m.group(0), s)
    s = s.replace('^', '**').replace('p/', '/').replace('plog', 'PLOG')
    s = s.replace('mylog', 'PLOG').replace('sqrtAbs', 'PSQRT').replace('np.', '').replace('|', '')
    s = s.replace('log', 'PLOG').replace('sqrt', 'PSQRT').replace('pi', '3.1415926535')
    s = s.replace('[', '').replace(']', '')
    if mrgp:
        tree = ast.parse(s, '', 'eval')
        s = _add_betas(tree.body, betas)
        if len(betas) != 0:
            raise ValueError('MRGP betas left over')
    if '@' in s:
        tree = _AQ().visit(ast.parse(s, mode='eval'))
        ast.fix_missing_locations(tree)
        s = ast.unparse(tree)
    return s


class _AQ(ast.NodeTransformer):
    def visit_BinOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.MatMult):
            return ast.Call(func=ast.Name('AQ', ast.Load()), args=[node.left, node.right], keywords=[])
        return node


def protect(e):
    """log(a) -> log|a|, a**r (r not an integer) -> |a|**r."""
    e = e.replace(lambda x: isinstance(x, sp.log) and not isinstance(x.args[0], sp.Abs),
                  lambda x: sp.log(sp.Abs(x.args[0])))
    e = e.replace(lambda x: isinstance(x, sp.Pow) and not (x.exp.is_integer is True)
                  and not isinstance(x.base, sp.Abs) and not (x.base.is_positive is True),
                  lambda x: sp.Pow(sp.Abs(x.base), x.exp))
    return e


def parse_model(model_str, features, est_name):
    syms = {f: sp.Symbol(f, real=True) for f in features}
    s = clean_model_string(model_str, features, est_name)
    local = dict(syms)
    local.update(FUNCS)
    e = parse_expr(s, local_dict=local)
    e = sp.sympify(e)
    if e.has(sp.I) or e.has(sp.zoo) or e.has(sp.nan) or e.has(sp.oo):
        raise ValueError('complex or infinite constant in the parsed model')
    return protect(e), [syms[f] for f in features]


def guards(e):
    """Expressions that must stay away from 0: bases of negative powers and arguments of logs."""
    out = []
    for node in sp.preorder_traversal(e):
        if isinstance(node, sp.Pow) and node.exp.is_number and (node.exp.is_negative is True):
            out.append(node.base)
        elif isinstance(node, sp.log):
            out.append(node.args[0])
        elif isinstance(node, (sp.tan, sp.cot, sp.sec, sp.csc)):
            out.append(sp.cos(node.args[0]) if isinstance(node, (sp.tan, sp.sec)) else sp.sin(node.args[0]))
    uniq = []
    seen = set()
    for g in out:
        k = sp.srepr(g)
        if k not in seen:
            seen.add(k)
            uniq.append(g)
    return uniq


def complexity(e):
    return sum(1 for _ in sp.preorder_traversal(e))
