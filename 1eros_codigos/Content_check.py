import os, pickle, gzip
import numpy as np
from scipy.io import loadmat

base = 'Italian'
# py_root = f'1-gramas\\output\\'
# with open(py_root + f"TIMELINE_{base}_3.pkl", "rb") as archivo:
#     TIMELINE_py = pickle.load(archivo)

mat_root =  f'Data\\Google\\' # f'1-gramas\\output\\'
TIMELINE_mat = loadmat(mat_root + f'TIMELINE_{base}_2.mat')['TIMELINE']
# print(TIMELINE_mat[0,0]._fieldnames)

nouns_mat = []
N = len(TIMELINE_mat[0])
for i in range(N):
    nouns_mat.append(TIMELINE_mat[0, :][i][0])
# print(f'Matlab : {len(nouns_mat)}')
print(list([TIMELINE_mat['word'][0,i] for i in range(N)]))
# nouns_py = list(TIMELINE_py.keys())
# print(f'Python : {len(nouns_py)}')

# for noun in nouns_mat:
#     if noun not in nouns_py:
#         print(noun)

# for i in range(N):
#     print(TIMELINE_mat[0, i][0][0])

# print(len(TIMELINE_py.keys()))

# print(len(TIMELINE_mat[0][:][0][0]))

# for i in TIMELINE_py.keys():
#     for j in range(N):
#         noun_mat = TIMELINE_mat[0, j][0][0]
#         if i == noun_mat:
#             print(i)