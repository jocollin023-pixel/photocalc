from yambopy import *
import h5py
ehpair_up=72
ehpair_dw=72
ehpair=144
nband=18
Nk =64
ewfc=np.zeros((Nk,nband,Nk,ehpair),dtype=complex)
index=np.zeros((ehpair*Nk))
ylat = YamboLatticeDB.from_db_file(filename='./SAVE/ns.db1')
yexc = YamboExcitonDB.from_db_file(ylat,'./GW/ndb.BS_diago_Q1')
for i in range(0,Nk):
	print(ylat.red_kpoints[i,0],ylat.red_kpoints[i,1],ylat.red_kpoints[i,2])
print(yexc.table.shape)
for i in  range(0,Nk*ehpair):
	index[i]=yexc.table[i,0]*1000000+yexc.table[i,1]+yexc.table[i,2]*0.0001+yexc.table[i,3]*1000
sorted_indices = np.argsort(index)
table=yexc.table
for i in range(0,Nk*ehpair):
	print(table[sorted_indices[i]])
#print(table[sorted_indices[5182],:])
#print(np.min(yexc.eigenvalues))
a=np.zeros((Nk,nband))
for q in range(1,1+Nk):
	str='GW/ndb.BS_diago_Q'+'%s'%q
	yexc = YamboExcitonDB.from_db_file(ylat,filename=str)
	ewfc_re=yexc.eigenvectors
	eeig=yexc.eigenvalues
	for ne in range(0,nband):
		a[q-1,ne]=yexc.eigenvalues[ne]
		for index in range(0,Nk*ehpair):
			ewfc[q-1,ne,index//ehpair,index%ehpair]=ewfc_re[ne,sorted_indices[index]]
		summ=0
		for i in range(0,72):
			for k in range(0,Nk):
				summ=summ+abs(ewfc[q-1,ne,k,i])**2
		print(summ)
	print(q)
ewfc_up=np.zeros((Nk,nband,Nk,ehpair_up),dtype=complex)
for i in range(0,ehpair_up):
	ewfc_up[:,:,:,i]=ewfc[:,:,:,i]
with h5py.File('exciton.hdf5', 'w') as f:
	f.create_dataset('ewfc',data=ewfc_up,dtype=complex)
	f.create_dataset('eeval',data=a)
print('finish writing')

