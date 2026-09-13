def get_equiv_pair(in_mat):
    outlst = []
    g = len(in_mat)
    for i in range(g):
        for j in range(i+1, g):
            s = in_mat[i][j]
            outlst.append(((i, j)*(s//2), (j, i)*(s//2)) if s%2 == 0 else
                          ((i, j)*(s//2)+(i,), (j, i)*(s//2)+(j,)))
    return outlst

def get_equiv_forms(in_form, in_equiv_pairs):
    outlst = []
    for a in range(len(in_form)):
        for pairs in in_equiv_pairs:
            if a + len(pairs[0]) <= len(in_form):
                if all(in_form[a+_] == pairs[0][_] for _ in range(len(pairs[0]))):
                    new_form = list(in_form)
                    for _ in range(len(pairs[0])):
                        new_form[a+_] = pairs[1][_]
                    if (a+len(pairs[0]) < len(in_form) and
                    new_form[a+len(pairs[0])] == new_form[a+len(pairs[0])-1]):
                        return (a+len(pairs[0])-1, [tuple(new_form)])
                    outlst.append(tuple(new_form))
                if all(in_form[a+_] == pairs[1][_] for _ in range(len(pairs[1]))):
                    new_form = list(in_form)
                    for _ in range(len(pairs[1])):
                        new_form[a+_] = pairs[0][_]
                    if (a+len(pairs[1]) < len(in_form) and
                    new_form[a+len(pairs[1])] == new_form[a+len(pairs[1])-1]):
                        return (a+len(pairs[1])-1, [tuple(new_form)])
                    outlst.append(tuple(new_form))
    return (-1, outlst)

def get_reduced_form(in_form, in_equiv_pairs):
    redlst = [in_form]
    rednum = [None]
    head, tail, rnum, form_set = 0, 1, 0, set()
    while head < tail:
        if len(redlst[-1]) == 0:
            break
        c = False
        for k in range(len(redlst[-1]) - 1):
            if redlst[-1][k] == redlst[-1][k+1]:
                form = redlst[-1][:k] + redlst[-1][k+2:]
                rednum.append(len(redlst)-1)
                redlst.append(form)
                head, tail, rnum, form_set, c = (len(redlst)-1,
                len(redlst), len(redlst)-1, set(), True)
                break
        if c:
            continue
        newhead = newtail = len(redlst)
        for a in range(head, tail):
            c, forms = get_equiv_forms(redlst[a], in_equiv_pairs)
            if c == -1:
                for form in forms:
                    if form not in form_set:
                        form_set.add(form)
                        redlst.append(form)
                        rednum.append(a)
                        newtail += 1
            else:
                form = forms[0]
                redlst.append(form)
                rednum.append(a)
                newhead, newtail = len(redlst)-1, len(redlst)
                break
        head, tail = newhead, newtail
    
    outlst = []
    while rnum != None:
        outlst.append(redlst[rnum])
        rnum = rednum[rnum]
    outlst.reverse()
    return outlst

def to_name(in_form, in_names, a, b):
    outstr = ""
    if len(in_form) == 0:
        return "1"
    for _ in range(len(in_form)):
        if a != None and _ == a:
            outstr += "("
        outstr += in_names[in_form[_]]
        if b != None and _ == b-1:
            outstr += ")"
    return outstr

def print_reduce_process(in_form, in_matrix, in_names):
    eqp = get_equiv_pair(in_matrix)
    rel = ""
    for i in range(len(in_matrix)):
        rel += (in_names[i] + "^2=")
    for i in range(len(in_matrix)):
        for j in range(i+1, len(in_matrix)):
            rel += ("(" + in_names[i] + in_names[j] + ")"
                    + "^" + str(in_matrix[i][j]) + "=")
    print(rel + "1")
    lst = get_reduced_form(in_form, eqp)
    if len(lst) == 1:
        print(to_name(in_form, in_names, None, None) + " is reduced")
    else:
        for a in range(len(lst)):
            if a == 0:
                    print(" ", end="")
            else:
                print("=", end="")
            if a == len(lst) - 1:
                print(to_name(lst[a], in_names, None, None))
            else:
                if len(lst[a]) > len(lst[a+1]):
                    for k1 in range(len(lst[a])-1):
                        if lst[a][k1] == lst[a][k1+1]:
                            k2 = k1+1
                            break
                else:
                    k1 = 0
                    while lst[a][k1] == lst[a+1][k1]:
                        k1 += 1
                    k2 = len(lst[a])-1
                    while lst[a][k2] == lst[a+1][k2]:
                        k2 -= 1
                print(to_name(lst[a], in_names, k1, k2+1))
            
    print()

cartan_mat = [[1,4,2],[4,1,3],[2,3,1]]
names = ["s1", "s2", "s3"]
long = (2, 1, 0, 1, 2, 0, 1, 0, 1)
to_reduce0 = (long + (0,))*2
to_reduce1 = (long + (1,))*2
to_reduce2 = (long + (2,))*2
to_reduced = (long)*2
print_reduce_process(long, cartan_mat, names)
print_reduce_process(to_reduce0, cartan_mat, names)
print_reduce_process(to_reduce1, cartan_mat, names)
print_reduce_process(to_reduce2, cartan_mat, names)
print_reduce_process(to_reduced, cartan_mat, names)

'''
================== Output ==================

s1^2=s2^2=s3^2=(s1s2)^4=(s1s3)^2=(s2s3)^3=1
s3s2s1s2s3s1s2s1s2 is reduced

s1^2=s2^2=s3^2=(s1s2)^4=(s1s3)^2=(s2s3)^3=1
 s3s2s1s2s3(s1s2s1s2)s1s3s2s1s2s3s1s2s1s2s1
=s3s2s1s2s3s2s1s2(s1s1)s3s2s1s2s3s1s2s1s2s1
=s3s2s1s2s3s2s1s2s3s2s1s2s3(s1s2s1s2)s1
=s3s2s1s2s3s2s1s2s3s2s1s2s3s2s1s2(s1s1)
=s3s2s1(s2s3s2)s1s2s3s2s1s2s3s2s1s2
=s3s2s1s3s2(s3s1)s2s3s2s1s2s3s2s1s2
=s3s2s1s3s2s1(s3s2s3)s2s1s2s3s2s1s2
=s3s2s1s3s2s1s2s3(s2s2)s1s2s3s2s1s2
=s3s2s1s3s2s1s2(s3s1)s2s3s2s1s2
=s3s2s1s3s2s1s2s1(s3s2s3)s2s1s2
=s3s2s1s3s2s1s2s1s2s3(s2s2)s1s2
=s3s2s1s3(s2s1s2s1)s2s3s1s2
=s3s2s1s3s1s2s1(s2s2)s3s1s2
=s3s2(s1s3)s1s2s1s3s1s2
=s3s2s3(s1s1)s2s1s3s1s2
=(s3s2s3)s2s1s3s1s2
=s2s3(s2s2)s1s3s1s2
=s2(s3s1)s3s1s2
=s2s1(s3s3)s1s2
=s2(s1s1)s2
=(s2s2)
=1

s1^2=s2^2=s3^2=(s1s2)^4=(s1s3)^2=(s2s3)^3=1
 s3s2s1s2s3s1s2s1(s2s2)s3s2s1s2s3s1s2s1s2s2
=s3s2s1s2s3s1s2s1s3s2s1s2s3s1s2s1(s2s2)
=s3s2s1s2s3s1s2(s1s3)s2s1s2s3s1s2s1
=s3s2s1s2s3s1s2s3(s1s2s1s2)s3s1s2s1
=s3s2s1s2s3s1s2s3s2s1s2(s1s3)s1s2s1
=s3s2s1s2s3s1s2s3s2s1s2s3(s1s1)s2s1
=s3s2s1s2(s3s1)s2s3s2s1s2s3s2s1
=s3s2s1s2s1(s3s2s3)s2s1s2s3s2s1
=s3s2s1s2s1s2s3(s2s2)s1s2s3s2s1
=s3(s2s1s2s1)s2s3s1s2s3s2s1
=s3s1s2s1(s2s2)s3s1s2s3s2s1
=s3s1s2(s1s3)s1s2s3s2s1
=s3s1s2s3(s1s1)s2s3s2s1
=s3s1(s2s3s2)s3s2s1
=s3s1s3s2(s3s3)s2s1
=s3s1s3(s2s2)s1
=(s3s1)s3s1
=s1(s3s3)s1
=(s1s1)
=1

s1^2=s2^2=s3^2=(s1s2)^4=(s1s3)^2=(s2s3)^3=1
 s3s2s1s2s3s1s2s1s2(s3s3)s2s1s2s3s1s2s1s2s3
=s3s2s1s2s3s1s2s1(s2s2)s1s2s3s1s2s1s2s3
=s3s2s1s2s3s1s2(s1s1)s2s3s1s2s1s2s3
=s3s2s1s2s3s1(s2s2)s3s1s2s1s2s3
=s3s2s1s2(s3s1)s3s1s2s1s2s3
=s3s2s1s2s1(s3s3)s1s2s1s2s3
=s3s2s1s2(s1s1)s2s1s2s3
=s3s2s1(s2s2)s1s2s3
=s3s2(s1s1)s2s3
=s3(s2s2)s3
=(s3s3)
=1

s1^2=s2^2=s3^2=(s1s2)^4=(s1s3)^2=(s2s3)^3=1
 s3s2s1s2s3(s1s2s1s2)s3s2s1s2s3s1s2s1s2
=s3s2s1s2s3s2s1s2(s1s3)s2s1s2s3s1s2s1s2
=s3s2s1s2s3s2s1s2s3(s1s2s1s2)s3s1s2s1s2
=s3s2s1s2s3s2s1s2s3s2s1s2(s1s3)s1s2s1s2
=s3s2s1s2s3s2s1s2s3s2s1s2s3(s1s1)s2s1s2
=s3s2s1(s2s3s2)s1s2s3s2s1s2s3s2s1s2
=s3s2s1s3s2(s3s1)s2s3s2s1s2s3s2s1s2
=s3s2s1s3s2s1(s3s2s3)s2s1s2s3s2s1s2
=s3s2s1s3s2s1s2s3(s2s2)s1s2s3s2s1s2
=s3s2s1s3s2s1s2(s3s1)s2s3s2s1s2
=s3s2s1s3s2s1s2s1(s3s2s3)s2s1s2
=s3s2s1s3s2s1s2s1s2s3(s2s2)s1s2
=s3s2s1s3(s2s1s2s1)s2s3s1s2
=s3s2s1s3s1s2s1(s2s2)s3s1s2
=s3s2(s1s3)s1s2s1s3s1s2
=s3s2s3(s1s1)s2s1s3s1s2
=(s3s2s3)s2s1s3s1s2
=s2s3(s2s2)s1s3s1s2
=s2(s3s1)s3s1s2
=s2s1(s3s3)s1s2
=s2(s1s1)s2
=(s2s2)
=1

'''