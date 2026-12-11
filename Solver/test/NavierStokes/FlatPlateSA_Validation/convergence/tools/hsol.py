import numpy as np, struct
def read_hsol(fn):
    b = open(fn,'rb').read()
    ftype, node, nel, it = struct.unpack_from('<4i', b, 128)
    off = 204; Q = []; G = []
    for e in range(nel):
        rank = struct.unpack_from('<i', b, off)[0]; off += 4
        dims = struct.unpack_from('<%di' % rank, b, off); off += 4*rank
        n = int(np.prod(dims))
        Q.append(np.frombuffer(b, '<f8', n, off).reshape(dims, order='F')); off += 8*n
        if ftype in (3, 9):
            ng = dims[0]
            g = np.frombuffer(b, '<f8', 3*n, off).reshape((3,)+tuple(dims), order='C')  # 3 consecutive arrays
            G.append(np.stack([np.frombuffer(b,'<f8',n,off+8*n*k).reshape(dims,order='F') for k in range(3)])); off += 24*n
        if ftype in (8, 9): off += 8
    return dict(type=ftype, iter=it, Q=Q, G=G)
def read_specmesh(fn):
    L = open(fn).read().split('\n'); nn, ne, _ = map(int, L[0].split())
    X = np.array([list(map(float, L[1+i].split())) for i in range(nn)])
    el, bc = [], []
    for e in range(ne):
        ids = list(map(int, L[1+nn+3*e].split())); el.append(X[np.array(ids)-1]); bc.append(L[1+nn+3*e+2].split())
    return np.array(el), bc
