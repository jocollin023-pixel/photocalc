import numpy as np
import h5py
import re
import numba
from numba import jit
import multiprocessing
import math
nat=8
nb=18
bmin=12
nq=64
Nk=64
Nq=64
Nmode=nmode=3*nat
#crystal=np.array([[0,0,0],[0.5,0.5,0.5]])
mass=np.array([79.904,79.904,79.904,51.9961,51.9961,79.904,79.904,79.904],dtype=complex)
mode1=np.loadtxt('mode.dat')#orth normal eigenvector
mode_reshape=np.reshape(mode1,(nq,nmode,nat,6))
mode=np.zeros((nq,nmode,nat,3),dtype=complex)
eph=np.zeros((nat,3,nq,nq,nb,nb),dtype=complex)
f2 =h5py.File('band.hdf5', 'r')
phh5=f2['phdisp']#remember unit convert meV
ph=np.zeros((Nq,Nmode),dtype=complex)
ph[:,:]=phh5[:,:]
# reorder and renormalize phonon mode
mev2ry=1/(13.6*1000)
print(np.max(ph))
#reorder q index
qlist=np.loadtxt('qlist')
qlist_r=np.zeros((nq,3))
a=np.array([[1.000000 , 0.577350 , 0.000000], 
              [  0.000000 , 1.154701 , 0.000000 ],
                [0.000000 , 0.000000 ,  0.267804]])
#a is reciption cell in reduced coordient which can be looked up in scf.out
c=np.linalg.inv(a)
for i in range(0,nq):
        qlist_r[i,:]=qlist[i,:]@c
for i in range(0,nq):
	for j in range(0,3):
		qlist_r[i,j]=round(qlist_r[i,j],3)
		qlist_r[i,j]=qlist_r[i,j]%1
#                if qlist_r[i,j]<0:
#                        qlist_r[i,j]=1+qlist_r[i,j]
norm1=np.zeros((nq))
for i in range(0,nq):
        for j in range(0,3):
                norm1[i]=norm1[i]+qlist_r[i,j]*(100**(-j))
sorted_indices = np.argsort(norm1)

outq=open('qorder','a')
for i in range(0,nq):
        for j in range(0,3):
                outq.write(str(qlist_r[sorted_indices[i],j]))
                outq.write('     ')
        outq.write('\n')


for q in range(0,nq):
	for nm in range(0,nmode):
		for n in range(0,nat):
			for c in range(0,3):
				mode[q,nm,n,c]=mode_reshape[q,nm,n,c*2]+1j*mode_reshape[q,nm,n,1+c*2]
#othernormal  mode eigenvector
f = h5py.File('CrBr3_elph.h5', 'r')
print('finish read phonon mode')
# read qe2pert data base
for n in range(1,nat+1):
	for c in range(1,4):
		rname='elph_'+'%s'%n+'_'+'%s'%c+'_r'
		iname='elph_'+'%s'%n+'_'+'%s'%c+'_i'
		real=f[rname]
		imag=f[iname]
		for b1 in range(0,nb):
			for b2 in range(0,nb):
				eph[n-1,c-1,:,:,b1,b2]=real[:,:,b1+bmin,b2+bmin]+1j*imag[:,:,b1+bmin,b2+bmin]
print('finish read qe2pert database')
#contrust elphmatrix

#def cal_vertex(k):
elph=np.zeros((Nk,nq,nmode,nb,nb),dtype=complex)
@jit(nopython=True)
def cal_vertex(elph,mode,sorted_indices,ph,mass,eph):
	for k in range(0,Nk):
		print(k)
		for q in range(0,nq):
			for nm in range(0,nmode):
				for b1 in range(0,nb):
					for b2 in range(0,nb):
						for n in range(0,nat):
							for c in range(0,3):
								if ph[q,nm].real > 0.0006:
									elph[k,q,nm,b1,b2]=elph[k,q,nm,b1,b2]+13.6*1000*(mode[q,nm,n,c]*eph[n,c,sorted_indices[q],k,b1,b2])*(1/(ph[q,nm]*mev2ry*mass[n]*1836))**0.5
	return(elph)
with h5py.File('elphgauge.hdf5', 'w') as f:
	elph_result=cal_vertex(elph,mode,sorted_indices,ph,mass,eph)
	f.create_dataset('elph',data=elph_result,dtype=complex)


