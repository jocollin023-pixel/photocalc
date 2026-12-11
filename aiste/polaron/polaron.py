import numpy as np
from scipy.interpolate import interpn
import h5py
import math
import datetime
import multiprocessing
import numba
from numba import jit, prange
nb=18
bmin=0
bminb=0
nstep = 100
Nmode=24
nq1=8
nq2=8
nq3=1
Nk=Nq=nq1*nq2*nq3
f = h5py.File('exph.hdf5', 'r') 
f2 =h5py.File('excitonGW18.hdf5', 'r')
f3 =h5py.File('band.hdf5', 'r')
banddata=f2['eeval']
band=np.zeros((Nk,nb))
phdata=f3['phdisp']
ph=np.zeros((Nq,Nmode),dtype=complex)
wfc=np.zeros((Nk,nb),dtype=complex)
afc=np.zeros((Nq,Nmode),dtype=complex)
afc_ca=np.zeros((Nmode),dtype=complex)
wfc_ca=np.zeros((nb),dtype=complex)
for q in range(0,Nq):
	for nm in range(0,Nmode):
		ph[q,nm]=phdata[q,nm]*0.001
print(banddata.shape)
for k in range(0,Nk):
	for b in range(0,nb):
		band[k,b]=banddata[k,b+bminb]
bandedge=np.min(band,axis=0)
print(bandedge[0])
print(np.max(band,axis=0))
	#open all elph matrix
	#def read_hdf5(i):
	#	elph=np.zeros((Nq,Nmode,4,4),dtype=complex)
	#	kx=i//121
	#	ky=(i//11)%11
	#	kz=i%11
	#	for j in range(0,Nq):
	#		qx= j//121
	#		qy=(j//11)%11
	#		qz=j%11
	#		database='%s'%i +'_'+'%s'%j
	#		elph[j:,:,:]=f[str(database)]
	#	return(elph)
def read_hdf5():
	elph=np.zeros((Nk,Nq,Nmode,nb,nb),dtype=complex)
	for b1 in range(0,nb):
		for b2 in range(0,nb):
			elph[:,:,:,b1,b2]=f['exph'][:,:,:,b1+bmin,b2+bmin]
	return(elph)


	# first guess wfc
norm = 0
for k in range(0,Nk):
	#	kx= k//(nq2*nq3)
	#	ky=(k//nq3)%nq2
	#	kz=k%nq3
	#	kxd=min(kx,nq1-kx)
	#	kyd=min(ky,nq2-ky)
	#	kzd=min(kz,nq3-kz)
	for b in range(0,nb):
		wfc[k,b]=1/(math.e**((-bandedge[0]+band[k,b])*5)+1)
		#	wfc[k,b]=math.e**((-kxd**2-kyd**2-kzd**2)/16)
		norm=norm+abs(wfc[k,b]**2)
wfc=wfc*(Nk**0.5)*(norm**(-0.5))
	#wfc[0,2]=(1331/3)**0.5
	#first guess afc
for q in range(0,Nq):
	for nm in range(0,Nmode):
		if ph[q,nm].real > 0.0005:
			afc[q,nm]= 50

print(bandedge[0])		
# from wfc construt afc
def cal_afc(q):
	afc_ca=np.zeros((Nmode),dtype=complex)
	qx= q//(nq3*nq2)
	qy=(q//nq3)%nq2
	qz=q%nq3
	for nm in range(0,Nmode):
		for k in range(0,Nk):
			kx= k//(nq3*nq2)
			ky=(k//nq3)%nq2
			kz=k%nq3
			k_x=(kx+qx)%nq1
			k_y=(ky+qy)%nq2
			k_z=(kz+qz)%nq3
			k_=k_x*(nq2*nq3)+k_y*nq3+k_z
			for b1 in range(0,nb):
				for b2 in range(0,nb):
					if ph[q,nm] > 0.00005: 
						afc_ca[nm]=afc_ca[nm]+(1/Nk)*(1/ph[q,nm])*(elph[k,q,nm,b2,b1]*wfc[k,b2])*wfc[k_,b1].conjugate()
	return(afc_ca)
@jit(nopython=True,parallel=True)
def cal_afcnumba(ph,wfc,afc,elph):
	for q in prange(0,Nq):
		qx= q//(nq3*nq2)
		qy=(q//nq3)%nq2
		qz=q%nq3
		for nm in range(0,Nmode):
			for k in range(0,Nk):
				kx= k//(nq3*nq2)
				ky=(k//nq3)%nq2
				kz=k%nq3
				k_x=(kx+qx)%nq1
				k_y=(ky+qy)%nq2
				k_z=(kz+qz)%nq3
				k_=k_x*(nq2*nq3)+k_y*nq3+k_z
				for b1 in range(0,nb):
					for b2 in range(0,nb):
						if ph[q,nm].real > 0.00005:
							afc[q,nm]=afc[q,nm]+(1/Nk)*(1/ph[q,nm])*(elph[k,q,nm,b2,b1]*wfc[k,b2])*wfc[k_,b1].conjugate()
	return(afc)

# calculate formation energy
def cal_ef(afc,wfc):
	Ef=0
	for k in range(0,Nk):
		for b in range(0,nb):
			Ef=Ef+(1/Nk)*(abs(wfc[k,b])**2)*(-bandedge[0]+band[k,b])
		for nm in range(0,Nmode):
			Ef=Ef-(1/Nq)*(abs(afc[k,nm])**2)*ph[k,nm]
	return(Ef)
# calculate formation energy in another way
def cal_ef2(afc):
	Ef=eigvalue[0]-bandedge[0]
	for k in range(0,Nk):
		for nm in range(0,Nmode):
			Ef=Ef+(1/Nq)*ph[k,nm]*(abs(afc[k,nm]))**2
	return(Ef)
def cal_eig(afc,wfc):
	E=0
	for k in range(0,Nk):
		for b in range(0,nb):
			E=E+(1/Nk)*band[k,b]*(abs(wfc[k,b]))**2
		for nm in range(0,Nmode):
			E=E-(2/Nq)*ph[k,nm]*(abs(afc[k,nm]))**2
	return(E)
def cal_elec(wfc):
	Ee=0
	for k in range(0,Nk):
		for b in range(0,nb):
			Ee=Ee+(1/Nk)*band[k,b]*(abs(wfc[k,b]))**2
	return(Ee)

def cal_elastic(afc):
        Eea=0
        for q in range(0,Nk):
                for nm in range(0,Nmode):
                        Eea=Eea+(1/Nq)*ph[k,nm]*(abs(afc[k,nm]))**2
        return(Eea)
			
#contrust operator kernel
def cal_kernel(i):
        matrix_ca=np.zeros((nb,Nk,nb),dtype=complex)
        k1x=i//(nq3*nq2)
        k1y=(i//nq3)%nq2
        k1z=i%nq3
        for b in range(0,nb):
                matrix_ca[b,i,b]=band[i,b]
        for j in range(0,Nk):
                k2x=j//(nq3*nq2)
                k2y=(j//nq3)%nq2
                k2z=j%nq3
                k_x=(k1x-k2x)%nq1
                k_y=(k1y-k2y)%nq2
                k_z=(k1z-k2z)%nq3
                k_=k_x*nq3*nq2+k_y*nq3+k_z
                for b1 in range(0,nb):
                        for b2 in range(0,nb):
                                for nm in range(0,Nmode):
                                        if ph[k_,nm] > 0.00005:
                                        	matrix_ca[b1,j,b2]=matrix_ca[b1,j,b2]-(2/Nq)*(afc[k_,nm].conjugate())*elph[j,k_,nm,b2,b1]
        return(matrix_ca)
@jit(nopython=True,parallel=True)
def cal_kernelnumba(ph,afc,wfc,elph,matrix):
	for i in prange(0,Nk):
		k1x=i//(nq3*nq2)
		k1y=(i//nq3)%nq2
		k1z=i%nq3
		for b in range(0,nb):
			matrix[i,b,i,b]=band[i,b]
		for j in range(0,Nk):
			k2x=j//(nq3*nq2)
			k2y=(j//nq3)%nq2
			k2z=j%nq3
			k_x=(k1x-k2x)%nq1
			k_y=(k1y-k2y)%nq2
			k_z=(k1z-k2z)%nq3
			k_=k_x*nq3*nq2+k_y*nq3+k_z
			for b1 in range(0,nb):
				for b2 in range(0,nb):
					for nm in range(0,Nmode):
						if ph[k_,nm].real > 0.00005:
							matrix[i,b1,j,b2]=matrix[i,b1,j,b2]-(2/Nq)*(afc[k_,nm].conjugate())*elph[j,k_,nm,b2,b1]
	return(matrix)

def cal_kernelplain():
	matrix_ca=np.zeros((Nk*nb,Nk*nb),dtype=complex)
	for i in range(0,Nk):
		k1x=i//(nq3*nq2)
		k1y=(i//nq3)%nq2
		k1z=i%nq3
		for b in range(0,nb):
			matrix_ca[nb*i+b,nb*i+b]=band[i,b]
		for j in range(0,Nk):
			k2x=j//(nq3*nq2)
			k2y=(j//nq3)%nq2
			k2z=j%nq3
			k_x=(k1x-k2x)%nq1
			k_y=(k1y-k2y)%nq2
			k_z=(k1z-k2z)%nq3
			k_=k_x*(nq2*nq3)+k_y*nq3+k_z
			for b1 in range(0,nb):
				for b2 in range(0,nb):
					for nm in range(0,Nmode):
						if ph[k_,nm]>0.00005:
							matrix_ca[nb*i+b1,nb*j+b2]=matrix_ca[nb*i+b1,nb*j+b2]-(2/Nq)*(afc[k_,nm].conjugate())*elph[j,k_,nm,b2,b1]
	return(matrix_ca)

# normalized wfc
def normalize(wfc):
	norm=0
	for k in range(0,Nk):
		for b in range(0,nb):
			norm =norm + abs(wfc[k,b])**2
	norm=norm**0.5
	wfc=wfc*(Nk**0.5)/norm 
	return(wfc)

if __name__ == '__main__':
	elph=read_hdf5()
	elph=elph*0.001
	for n in range(0,nstep):
		# only guess wfc
		#afc=np.zeros((Nq,Nmode),dtype=complex)
		#afc=cal_afcnumba(ph,wfc,afc,elph)

		#print('finish afc calculation')
		nph=0
		for q in range(0,Nq):
			for nm in range(0,Nmode):
				nph=nph +abs(afc[q,nm])**2
		print('nph=',nph)	
		matrix=np.zeros((Nk,nb,Nk,nb),dtype=complex)
		kernel=cal_kernelnumba(ph,afc,wfc,elph,matrix)
		matrix=np.reshape(kernel,(Nk*nb,Nk*nb))
		print('finish matrix calculation')
		eigvalue, eigvector=np.linalg.eigh(matrix)
		#print(np.min(eigvalue))
		#print(eigvalue[0],eigvalue[1],eigvalue[2],eigvalue[3])
		#for i in range(0,Nk*nb):
		#	print(i,eigvalue[i])
		wfc=eigvector[:,0]
		wfc=np.reshape(wfc,(Nk,nb))
		wfc=normalize(wfc)
		ef=cal_ef(afc,wfc)
		ef2=cal_ef2(afc)
		e_eig=cal_eig(afc,wfc)
		Ee=cal_elec(wfc)
		Eea=cal_elastic(afc)
		eigvtest=matrix@eigvector[:,0]
		eigv_sub=eigvalue[0]*eigvector[:,0]-eigvtest
		print(np.max(abs(eigv_sub)))
		print(ef)
		print(ef2)
		print(e_eig)
		print(Ee)
		print(eigvalue[0]-Ee)
		print(eigvalue[0]-bandedge[0]-0.5*(eigvalue[0]-Ee))
		# guess both wfc and afc
		afc=np.zeros((Nq,Nmode),dtype=complex)
		afc=cal_afcnumba(ph,wfc,afc,elph)
		nph=0
		for q in range(0,Nq):
			for nm in range(0,Nmode):
				nph=nph +abs(afc[q,nm])**2
		print('nph=',nph)

		out=open('energy','a')
		out.write(str(n))
		out.write('	')
		out.write(str(ef))
		out.write('	')
		out.write(str(Eea.real))
		out.write('\n')
		out.close()
	with h5py.File('polaron.hdf5', 'w') as f:
		f.create_dataset('wfc',data=wfc,dtype=complex)
		f.create_dataset('afc',data=afc,dtype=complex)


	


	

		




	
