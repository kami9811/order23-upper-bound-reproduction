


def key_graph(code,n):
    val=[int(code[i:i+16],16) for i in range(0,64,16)];g=[[23 if i==j else -1 for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i):
            e=i*(i-1)//2+j
            if val[e//64]>>(e%64)&1:g[i][j]=g[j][i]=3
    return g
