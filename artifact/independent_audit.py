"""Second implementation of the 0.60006 certificate audit (standard library).

This file does not import the original verifier, LP code, or cached H values.
It integrates each affine row segment with Fraction arithmetic, checks the
finite inequalities, independently certifies the interpolation error through
Bernstein coefficients, and checks every original feasible grid quadruple.

python independent_audit.py --report independent_audit_result.json
"""
import argparse
import hashlib
import json
import math
import time
from fractions import Fraction as F
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


# Bivariate polynomial utilities. Keys are powers of local coordinates u,v.
def add(*ps):
    out = {}
    for p in ps:
        for key, value in p.items():
            out[key] = out.get(key, F(0)) + value
    return {k: v for k, v in out.items() if v}


def scale(p, value):
    return {k: value*v for k, v in p.items() if value*v}


def mul(p, q):
    out = {}
    for (a,b), x in p.items():
        for (c,d), y in q.items():
            key = (a+c,b+d)
            out[key] = out.get(key,F(0)) + x*y
    return {k:v for k,v in out.items() if v}


def bernstein_coefficients(p):
    require(all(a<=3 and b<=2 for a,b in p), 'unexpected polynomial degree')
    return [sum((value * F(math.comb(k,a),math.comb(3,a))
                 * F(math.comb(l,b),math.comb(2,b))
                 for (a,b),value in p.items() if a<=k and b<=l),F(0))
            for k in range(4) for l in range(3)]


def restrict_half(p, iu, iv):
    # Substitute u=(iu+U)/2 and v=(iv+V)/2.
    out = {}
    for (a,b),value in p.items():
        for c in range(a+1):
            for d in range(b+1):
                factor=F(math.comb(a,c)*math.comb(b,d)*iu**(a-c)*iv**(b-d),2**(a+b))
                key=(c,d)
                out[key]=out.get(key,F(0))+value*factor
    return {k:v for k,v in out.items() if v}


def certify_nonnegative(p, depth=0):
    coeffs=bernstein_coefficients(p)
    if min(coeffs)>=0:
        return 1,depth,min(coeffs)
    require(depth<5, 'interpolation Bernstein check did not certify a cell')
    results=[certify_nonnegative(restrict_half(p,iu,iv),depth+1)
             for iu in (0,1) for iv in (0,1)]
    return sum(x[0] for x in results),max(x[1] for x in results),min(x[2] for x in results)


def audit(path):
    start=time.monotonic()
    encoded=path.read_bytes()
    raw=json.loads(encoded)
    D=raw['denominator'];a=raw['numerators'];n=len(a)-1
    require(type(D) is int and D>0 and n>0,'invalid dimensions')
    require(all(len(row)==n+1 for row in a),'non-square table')
    require(all(type(v) is int and 0<=v<=D for row in a for v in row),'invalid entry')
    h=[[F(v,D) for v in row] for row in a]
    mesh=[F(i,n) for i in range(n+1)]
    target=F(30003,50000)

    rows=[];columns=[];diagonals=[]
    for i in range(n+1):
        require(h[i][0]==0 and h[i][n]==1,'endpoint failure')
        for j in range(n):
            rows.append(h[i][j+1]-h[i][j])
            columns.append(h[j+1][i]-h[j][i])
    require(0<min(rows) and max(rows)<=F(4,n),'row monotonicity/Lipschitz failure')
    require(max(columns)<=F(4,n),'first-coordinate bound failure')
    for i in range(n):
        diagonals.extend([h[i][i+1]+h[i+1][i]-2*h[i][i],
                          2*h[i+1][i+1]-h[i][i+1]-h[i+1][i]])
    require(min(diagonals)>0,'continuous diagonal monotonicity failure')

    # Integrate slope*y + intercept using its antiderivative.
    integrals=[]
    for i,row in enumerate(h):
        primitive=[F(0)]
        for j in range(n):
            slope=(row[j+1]-row[j])*n
            intercept=row[j]-slope*mesh[j]
            increment=intercept*(mesh[j+1]-mesh[j])+slope*(mesh[j+1]**2-mesh[j]**2)/2
            primitive.append(primitive[-1]+increment)
        integrals.append(primitive)
    H=[[mesh[j]*h[i][j]-(integrals[i][j]-integrals[i][i])
        for j in range(n+1)] for i in range(n+1)]

    phi1=[]
    for i in range(n+1):
        for j in range(max(0,i-1),n+1):
            value=H[i][j]+1-mesh[j]-F(2,n*n)
            require(value>=target, f'Phi1 failure at {i,j}')
            phi1.append((value,(i,j)))
    count2=0;best2=None
    for i in range(n+1):
        for j in range(max(0,i-1),n+1):
            for l in range(max(0,n-j-1),n+1):
                value=H[i][j]+H[n-j][l]+(1-h[i][j])*(1-mesh[l])-F(4,n*n)
                require(value>=target,f'Psi failure at {i,j,l}')
                if best2 is None or value<best2[0]:best2=(value,(i,j,l))
                count2+=1
    best1=min(phi1)
    print('Exact finite constraints: PASS',flush=True)

    # Compute H on every continuous square from independent primitives.
    U={(1,0):F(1)};one_minus_U={(0,0):F(1),(1,0):F(-1)}
    bern_leaves=0;bern_depth=0;bern_min=None
    for i in range(n):
        for j in range(n):
            row_polys=[];row_integrals=[]
            for r in (i,i+1):
                dj=h[r][j+1]-h[r][j];di=h[r][i+1]-h[r][i]
                row_polys.append({(0,0):h[r][j],(0,1):dj})
                # P_r(s)-P_r(t), including the signed integral case.
                row_integrals.append({(0,0):integrals[r][j]-integrals[r][i],
                                      (0,1):h[r][j]/n,(0,2):dj/(2*n),
                                      (1,0):-h[r][i]/n,(2,0):-di/(2*n)})
            local_h=add(mul(one_minus_U,row_polys[0]),mul(U,row_polys[1]))
            local_integral=add(mul(one_minus_U,row_integrals[0]),mul(U,row_integrals[1]))
            local_H=add(mul({(0,0):mesh[j],(0,1):F(1,n)},local_h),scale(local_integral,-1))
            corners={(0,0):H[i][j],(1,0):H[i+1][j]-H[i][j],
                     (0,1):H[i][j+1]-H[i][j],
                     (1,1):H[i+1][j+1]-H[i+1][j]-H[i][j+1]+H[i][j]}
            error=add(local_H,scale(corners,-1),{(0,0):F(2,n*n)})
            leaves,depth,lower=certify_nonnegative(error)
            bern_leaves+=leaves;bern_depth=max(bern_depth,depth)
            if bern_min is None or lower<bern_min:bern_min=lower
    print('All continuous H interpolation cells: PASS (exact Bernstein coefficients)',flush=True)

    # Exhaust all original feasible four-parameter grid points, rather than
    # assuming the boundary reduction in this diagnostic check.
    den=2*n*D
    Q=[]
    for row in H:
        values=[x*den for x in row]
        require(all(x.denominator==1 for x in values),'unexpected H denominator')
        Q.append([x.numerator for x in values])
    best4=None;count4=0
    for i in range(n+1):
        for j in range(i,n+1):
            for k in range(n-j,n+1):
                boundary_j=n-k;boundary_i=min(i,boundary_j)
                for l in range(k,n+1):
                    value=Q[i][j]+Q[k][l]+2*(n-l)*(D-a[i][j])
                    reduced=Q[boundary_i][boundary_j]+Q[k][l]+2*(n-l)*(D-a[boundary_i][boundary_j])
                    require(value>=reduced, f'grid boundary reduction failure at {i,j,k,l}')
                    require(value*target.denominator>=target.numerator*den,'original grid failure')
                    if best4 is None or value<best4[0]:best4=(value,(i,j,k,l))
                    count4+=1
    print('All original feasible grid quadruples: PASS',flush=True)

    return {'verdict':'PASS','n':n,'table_denominator':D,'target':str(target),
            'sha256':hashlib.sha256(encoded).hexdigest(),
            'arithmetic':'fractions.Fraction and unbounded Python integers',
            'phi1_count':len(phi1),'phi1_min_after_error':str(best1[0]),'phi1_argmin':best1[1],
            'psi_count':count2,'psi_min_after_error':str(best2[0]),'psi_argmin':best2[1],
            'proven_minimum':str(min(best1[0],best2[0])),
            'margin_above_target':str(min(best1[0],best2[0])-target),
            'row_min_increment':str(min(rows)),'diagonal_min_increment':str(min(diagonals)),
            'interpolation_cells':n*n,'bernstein_leaf_boxes':bern_leaves,
            'bernstein_max_depth':bern_depth,'bernstein_min_coefficient':str(bern_min),
            'original_four_grid_count':count4,'original_four_grid_min':str(F(best4[0],den)),
            'original_four_grid_argmin':best4[1],'seconds':time.monotonic()-start}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('data',nargs='?',type=Path,default=Path(__file__).with_name('pricing_certificate.data.json'))
    parser.add_argument('--report',type=Path)
    args=parser.parse_args()
    result=audit(args.data)
    output=json.dumps(result,indent=2)
    print(output,flush=True)
    if args.report:args.report.write_text(output+'\n',encoding='utf-8')
