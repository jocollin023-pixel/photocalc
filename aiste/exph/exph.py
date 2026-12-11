import numpy as np
import h5py
import numba 
from numba import jit
from numba import prange
import multiprocessing
import datetime
Nk=Nq=NQ=64
ne=18
nv=12
nc=6
ehpair=72
Nmode =24
f1 = h5py.File('elph.hdf5', 'r')
f2 = h5py.File('exciton.hdf5', 'r')
f3 = h5py.File('kmesh.hdf5', 'r')
print(list(f2))
ewfch5=f2['ewfc']
elphh5=f1['elph']
print(elphh5.shape)
mesh1h5=f3['mesh+']
mesh2h5=f3['mesh-']
ewfc_re=np.zeros((Nk,ne,Nk,ehpair),dtype=complex)
elph=np.zeros((Nk,Nk,Nmode,nc+nv,nc+nv),dtype=complex)
mesh1=np.zeros((Nk,Nk),dtype=complex)
mesh2=np.zeros((Nk,Nk),dtype=complex)
ewfc_re[:,:,:,:]=ewfch5[:,:,:,:]
elph[:,:,:,:,:]=elphh5[:,:,:,:,:]
mesh1=mesh1h5[:,:]
mesh2=mesh2h5[:,:]
ewfc=np.reshape(ewfc_re,(Nk,ne,Nk,nv,nc))
exph=np.zeros((NQ,Nq,Nmode,ne,ne),dtype=complex)
#exph=np.zeros((Nk,Nq,Nmode,ne,ne),dtype=complex)
@jit(nopython=True,parallel=True)
def cal_exph(exph,elph,ewfc,mesh1,mesh2):
	for Q in prange(0,NQ):
		print('Q=',Q)
		for q in prange(0,Nq):
		#	print('q=',q)
			Q2=mesh1[Q,q]
			for nm in range(0,Nmode):
				for b1 in range(0,ne):
					for b2 in range(0,ne):
						for kc1 in range(0,Nk):
							kc2=mesh1[kc1,q]
							kv1=mesh2[kc1,Q]
							kv2=mesh2[kv1,q]
							for v1 in range(0,nv):	
								for v2 in range(0,nv):
									for c in range(0,nc):
										exph[Q,q,nm,b1,b2]=exph[Q,q,nm,b1,b2]-ewfc[Q,b1,kc1,v1,c]*(ewfc[Q2,b2,kc1,v2,c].conjugate())*elph[kv2,q,nm,v2,v1]
							for c1 in range(0,nc):
								for c2 in range(0,nc):
									for v in range(0,nv):
										exph[Q,q,nm,b1,b2]=exph[Q,q,nm,b1,b2]+ewfc[Q,b1,kc1,v,c1]*(ewfc[Q2,b2,kc2,v,c2].conjugate())*elph[kc1,q,nm,c1+nv,c2+nv]
	return(exph)
exph_result=cal_exph(exph,elph,ewfc,mesh1,mesh2)
with h5py.File('exph.hdf5', 'w') as f:
	f.create_dataset('exph',data=exph_result)	 

