"""Treatment contrasts and two-way products, shared by OLS, GLM and Cox."""
import numpy as np


def encode(method,cols,rows,options):
    start = 3 if method=="cox" else 2
    names = cols[start:]
    refs = options.get("references",{})
    products = options.get("interactions",[])
    blocks,terms,at = {},[],{}
    encoding = [["Variable","Level","Reference","Term"]]
    for j,name in enumerate(names,start):
        values = [str(r[j]).strip() for r in rows]
        if not all(values):
            raise ValueError(name+" 含缺失值")
        try:
            numeric = np.asarray(values,float)
        except ValueError:
            numeric = None
        if numeric is not None and name not in refs:
            if not np.isfinite(numeric).all():
                raise ValueError(name+" 含无效数字")
            blocks[name] = [(name,numeric)]
            at[name] = float(numeric.mean())
            continue
        levels = sorted(set(values))
        if not 2<=len(levels)<=12 or any(v.casefold() in ("na","nan","n/a","null","none","inf","-inf") for v in levels):
            raise ValueError(name+" 需 2–12 个无缺失类别")
        ref = refs.get(name,levels[0])
        if ref not in levels:
            raise ValueError(name+" 的参照组已不存在，请重新选择")
        at[name] = ref
        blocks[name] = []
        for level in levels:
            label = f"{name}[{level}]"
            encoding.append([name,level,ref,label if level!=ref else "Reference"])
            if level!=ref:
                blocks[name].append((label,np.asarray([float(v==level) for v in values])))
    base = [pair for key in names for pair in blocks[key]]
    terms = [key for key,_ in base]
    pairs = []
    for left,right in products:
        for a,_ in blocks[left]:
            for b,_ in blocks[right]:
                pairs.append((terms.index(a),terms.index(b)))
                terms.append(a+" × "+b)
    if len(terms)>32 or len(set(terms+["Intercept"]))!=len(terms)+1:
        raise ValueError("展开后项名冲突或超过 32 个系数，请减少交互或更改变量名")

    def expand(matrix):
        with np.errstate(over="raise",invalid="raise"):
            return np.column_stack([matrix,*[matrix[:,i]*matrix[:,j] for i,j in pairs]])

    raw = np.column_stack([v for _,v in base])
    X = expand(raw)
    out = [list(r[:start])+v.tolist() for r,v in zip(rows,X)]
    context = dict(encoding=encoding,interactions=products)
    if method!="cox":
        first = names[0]
        categorical = isinstance(at[first],str)
        count = len(blocks[first])
        if categorical:
            axis = [at[first]]+[r[1] for r in encoding[1:] if r[0]==first and r[1]!=at[first]]
            focal = np.vstack([np.zeros(count),np.eye(count)])
        else:
            focal = np.linspace(raw[:,0].min(),raw[:,0].max(),101)[:,None]
            axis = focal[:,0].tolist()
        grid = np.zeros((len(axis),raw.shape[1]))
        grid[:,:count] = focal
        for k,(term,val) in enumerate(base[count:],count):
            if term in names and not isinstance(at[term],str):
                grid[:,k] = at[term]
        context.update(grid=expand(grid),axis=axis,categorical=categorical,first=first,
                       fixed=[[name,at[name]] for name in names[1:]])
    return cols[:start]+terms,out,context


def diagnostics(X,terms,fit=None):
    # Centering is equivalent to including an intercept in auxiliary regressions.
    scaled = (X-X.mean(axis=0))/X.std(axis=0)
    vif = np.diag(np.linalg.inv(scaled.T@scaled/len(X)))
    tables = {"VIF":[["Term","VIF","Tolerance"]]+[[key,float(v),float(1/v)] for key,v in zip(terms,vif)]}
    if fit is not None:
        from statsmodels.stats.diagnostic import het_breuschpagan
        lm,p,f,fp = het_breuschpagan(fit.resid,fit.model.exog,robust=True)
        tables["Heteroscedasticity"] = [["Test","LM","df","p","F","F p"],
                                         ["Koenker–Breusch–Pagan",lm,len(terms),p,f,fp]]
    return tables
