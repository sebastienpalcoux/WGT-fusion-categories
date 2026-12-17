"""Look up a dimension and its certified infinite families."""
from pathlib import Path
import argparse, csv, gzip, sys
from math import prod
HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'verification' / 'dimension' / 'continuation' / 'families'
sys.path.insert(0, str(SOURCE))
import manyrules
LIMIT = 216000**2
if not __debug__:
    raise RuntimeError("Enable Python assertions for this check.")


def powers(n):
    F = {}
    p = 2
    while p*p <= n:
        h = 0
        while n % p == 0:
            n //= p
            h += 1
        if h > 1:
            F[p] = h
        p += 1 if p == 2 else 2
    return F


def read(name, select):
    with gzip.open(SOURCE/(name + '.tsv.gz'), 'rt') as f:
        first = next(f).rstrip('\n').split('\t')
        for line in f:
            n = int(line.partition('\t')[0])
            if select(n):
                values = line.rstrip('\n').split('\t')
                assert len(values) == len(first)
                yield n, dict(zip(first, values))


def exponents(M, F, detail):
    rows = list(read('rays', lambda n: n == M))
    assert len(rows) == 1
    sets = rows[0][1]['free_prime_sets'].split()
    extra = {(8,8,6,0):5, (9,6,6,0):5, (9,6,7,0):5, (9,7,6,0):5, (9,6,0,6):7}
    key=tuple(F.get(p,0) for p in (2,3,5,7))
    if set(F) <= {2,3,5,7} and key in extra:
        assert sets == ['-']
        print('The original exponent index left this row open. By',detail('audit:addendum'))
        print('the exponent at',extra[key],'is unrestricted, keeping the other caps.')
        return
    print('\nExponents at the primes of Q by', detail('audit:rays'))
    if sets == ['-']:
        print('No nonempty set passed this test.' if F else 'Q has no primes.')
        return
    print('Each line is a separate family. An asterisk allows every nonnegative exponent.')

    for group in sets:
        free = set(map(int, group.split(',')))
        assert free <= F.keys()
        print('  ', ' '.join(f'{p}^*' if p in free else f'{p}^[0,{e}]' for p,e in F.items()))


def replacements(M, F, detail, show_all):
    bases = {M // p**e: p for p,e in F.items()}
    want = set(bases)
    if M < LIMIT:
        want.add(M)
    E = {n: list(map(int, r['possible_odd_primes'].split()))
         for n,r in read('exceptions', want.__contains__)}
    assert set(E) == want
    print('\nOne new or replacement prime by', detail('audit:fresh'))
    print('In each line p can be any odd prime outside the indicated exceptions')
    print('and coprime to the remaining base. Its exponent is unrestricted.')
    for n in sorted(want, reverse=True):
        q = bases.get(n)
        op = 'Adjoin to Q' if q is None else f'Replace {q}^{F[q]}'
        x = E[n]
        if n in (2**a*3**4*r**4 for a in (6,7,8,9) for r in (5,7)):
            x=[p for p in x if p not in (37,41)]
            op+=' (including '+detail('fam:swap41')+')'
        assert x == sorted(set(x)) and all(n % p for p in x)
        print(f'  {op} (base {n})', end='    ')
        if not x:
            print('No exceptions')
        elif show_all or len(x) <= 12:
            print('Unresolved by this test', *x)
        else:
            print(f'{len(x)} exceptions through {x[-1]}. Use --exceptions to list them.')



def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('dimension', type=int, help='integer from 1 through 216000 squared')
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument('--divisors', action='store_true', help='emit one TSV row per square-full divisor')
    mode.add_argument('--exceptions', action='store_true', help='show every exceptional odd prime')
    args = ap.parse_args()
    if not 1 <= args.dimension <= LIMIT:
        ap.error("outside the ledger range")
    F = powers(args.dimension)
    M = prod(p**h for p,h in F.items())
    num = prod(F.values())
    rows = sorted(read('ledger', lambda n: M % n == 0))
    assert len(rows) == len(dict(rows)) == num-(M == LIMIT)
    assert all(r[k] and not r[k].startswith('OPEN') for k in ('ordinary','positive') for n,r in rows)
    if args.divisors:
        print(*rows[0][1], sep='\t')
        for n,r in rows:
            print(*r.values(), sep='\t')
        if M == LIMIT:
            print(M, '2^12 3^6 5^6', 'outside', 'outside', 'OPEN', 'p11:end', '', sep='\t')
        return
    with (HERE/'rules.tsv').open() as f:
        labels = {r['label']: r for r in csv.DictReader(f, delimiter='\t')}

    def detail(s):
        info = labels.get(s.split('.')[0])
        if not info:
            return s
        return f'{s} ({info["number"]}, p. {info["page"]})'


    print('Input',args.dimension,' Q =',M,'=', ' '.join(f'{p}^{h}' for p,h in F.items()) or '1')
    print('Covered in both table columns',len(rows),'of',num,'square-full divisors, including 1.')
    if M == LIMIT:
        print('Ordinary case open at Q. Positive case excluded by', detail('p11:end')+'.')
        print('Only Q itself can obstruct the following extensions, for a fresh prime p.')
        print('  Q p^2 with p > 5 by',detail('f16:add'))
        print('  Q p^3 with p >= 17 by',detail('audit:cubes'))
        print('  Q p^j with p > 960 and any j by',detail('f16:extra960'))
    else:
        row = rows[-1][1]
        assert int(row['M']) == M
        for k in ['ordinary','positive','old_ordinary','old_positive']:
            print(k.replace('_',' '),' -> ',' + '.join(map(detail,row[k].split('+'))))
            if row[k] == 'fam:multisquare':
                print('  chart parameters (p,N,t) =',manyrules.proof(F,k=='positive')[1:])
        exponents(M, F, detail)
    replacements(M, F, detail, args.exceptions)
    print('\nEach family also permits all divisors and a square-free factor coprime')
    print('to the displayed primes. Test exceptions alone give no evidence of existence.')
    if M == LIMIT:
        print('For Q itself only the replacement lines give unconditional exclusions.')
        return


    for A,k,how in [
        (176400**2,'cloud:adjoin','p^2 for every p > 7'),
        (5*88200**2,'f5:adjoin','p^2 for every p > 7'),
        (12*54000**2,'audit:cubes','p^3 for p >= 17'),
        (LIMIT,'f16:add','p^2 for every p > 5'),
        (LIMIT,'audit:cubes','p^3 for p >= 17'),
        (LIMIT//3,'audit:cubes','p^3 for p > 5'),
        (LIMIT//5,'audit:cubes','p^3 for p > 5')]:
        if A%M == 0:
            print('Q admits',how,'by',detail(k)+'.')
    if set(F) <= {2,3,5,7} and F.get(5,0) <= 2 and F.get(7,0) <= 2:
        print('The exponents at 2 and 3 are unrestricted by',detail('fam:dual-hereditary')+'.')
    if set(F) <= {2,3,5} and F.get(2,0) <= 9 and F.get(3,0) <= 7:
        print('One can replace the factor at 5 by any power of any prime r > 3')
        print('and include a different prime p > 3 to exponent two by',detail('ray8:replacement')+'.')
    if any(F.keys() <= S for S in ({2,3,5},{2,3,7},{2,5,7})):
        print('See',detail('family:boxes'),'and the updated bounds in',detail('ray8:consequences')+'.')


if __name__ == '__main__':
    main()

