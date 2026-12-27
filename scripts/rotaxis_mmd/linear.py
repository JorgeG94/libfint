"""Common subexpressions in sets of linear forms.

A form is a dict {variable: Fraction}.  `share` pulls the pair of terms that
occurs, up to a common scale, in the most forms out into a new variable, and
repeats until no pair occurs twice.  Greedy, exact, deterministic.
"""

from collections import defaultdict
from fractions import Fraction


def normalise(form):
    """(scale, frozen form with leading coefficient 1)."""
    items = sorted(form.items())
    lead = items[0][1]
    return lead, tuple((v, c / lead) for v, c in items)


def share(forms, next_var):
    """Rewrite `forms` in place.  Returns [(new variable, form)] in the order
    they have to be computed; new variables are numbered from next_var."""
    forms = [f for f in forms]
    uses = defaultdict(set)              # (i, j, ratio) -> forms containing it

    def keys(form, only=None):
        vs = sorted(form)
        for x, i in enumerate(vs):
            for j in vs[x + 1:]:
                if only is None or i in only or j in only:
                    yield (i, j, form[j] / form[i])

    for n, f in enumerate(forms):
        for k in keys(f):
            uses[k].add(n)
    # buckets by use count, so the best pair is found without a full scan
    buckets = defaultdict(set)
    for k, s in uses.items():
        if len(s) > 1:
            buckets[len(s)].add(k)

    def move(k, old, new):
        if old > 1:
            buckets[old].discard(k)
        if new > 1:
            buckets[new].add(k)

    made = []
    top = max(buckets, default=0)
    while top > 1:
        if not buckets[top]:
            top -= 1
            continue
        i, j, ratio = min(buckets[top])
        where = sorted(uses[(i, j, ratio)])
        var = next_var
        next_var += 1
        made.append((var, {i: Fraction(1), j: ratio}))
        for n in where:
            f = forms[n]
            for k in list(keys(f, (i, j))):
                s = uses[k]
                s.discard(n)
                move(k, len(s) + 1, len(s))
            scale = f.pop(i)
            f.pop(j)
            f[var] = scale
            for k in list(keys(f, (var,))):
                s = uses[k]
                s.add(n)
                move(k, len(s) - 1, len(s))
        top = max((b for b, s in buckets.items() if s), default=0)
    return made


def adds(forms):
    return sum(max(len(f) - 1, 0) for f in forms)
