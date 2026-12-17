from flint import arb

def upper_max(*values):
    """Maximize outward upper endpoints, never overlapping balls themselves."""
    vals = list(values[0]) if len(values) == 1 else list(values)
    if not vals:
        raise ValueError("empty maximum")
    ends = [arb(v).upper() for v in vals]
    if not all(x.is_finite() and x.is_exact() for x in ends):
        raise ArithmeticError("nonfinite or nonexact upper endpoint")
    return max(ends)

def require(condition, message):
    if not condition:
        raise ArithmeticError(message)
