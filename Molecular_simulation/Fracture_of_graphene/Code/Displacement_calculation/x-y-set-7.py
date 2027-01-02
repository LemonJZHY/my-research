from itertools import islice
import math
import linecache
import numpy as np
from numpy.random import randn


x0=103.191
y0=153.846
v=0.44
vk=(3-v)/(1+v)
e=208.9
otherk=3.0
	
atom_id,x1,y1,z1 = [],[],[],[]
natoms=int(linecache.getline('zz-outer.xyz',1))
with open('zz-outer.xyz','r') as f1:
	for eachLine in islice(f1,2,None):
		(tmp1,tmp2,tmp3,tmp4) = eachLine.split()
		atom_id.append(tmp1)
		x1.append(tmp2)
		y1.append(tmp3)
		z1.append(tmp4)
		
list_fa=[0,15,30,45,60,75,90]
for fa2 in list_fa:
	ux,uy=[],[]
	fa=fa2*math.pi/180
	k1=math.sin(fa)*otherk/1000
	k2=math.cos(fa)*otherk/1000

	for i in range(natoms):
		tmp_x=float(x1[i])-x0
		tmp_y=float(y1[i])-y0
		tmp_r=math.sqrt(math.pow(tmp_x,2)+math.pow(tmp_y,2))
		si=math.atan2(tmp_y,tmp_x)
		tmp_ux=((1+v)/e)*(math.sqrt(tmp_r/2/math.pi))*(k1*math.cos(si/2)*(vk-1+2*math.pow(math.sin(si/2),2))+k2*math.sin(si/2)*(vk+1+2*math.pow(math.cos(si/2),2)))*100
		tmp_uy=((1+v)/e)*(math.sqrt(tmp_r/2/math.pi))*(k1*math.sin(si/2)*(vk+1-2*math.pow(math.cos(si/2),2))-k2*math.cos(si/2)*(vk-1-2*math.pow(math.sin(si/2),2)))*100
		ux.append(tmp_ux)
		uy.append(tmp_uy)

	m=0
	n=natoms
	with open('x-y-set-'+str(fa2)+'.data','w') as f2:	
		for i in range(natoms):
			m += 1
			uxx=str(float('%.8f'%ux[i]))
			commend_x='variable '+str(m)+' atom '+'"x['+atom_id[i]+']+('+uxx+')"'
			f2.write(commend_x+'\n')
		m=0
		f2.write('\n'*1)
		for i in range(natoms):
			n += 1
			uyy=str(float('%.8f'%uy[i]))
			commend_y='variable '+str(n)+' atom '+'"y['+atom_id[i]+']+('+uyy+')"'
			f2.write(commend_y+'\n')
		n=natoms
		f2.write('\n'*1)
		for i in range(natoms):
			m+=1
			n+=1
			commend_set='set atom '+atom_id[i]+' x v_'+str(m)+' y v_'+str(n)+' z 0'
			f2.write(commend_set+'\n')

print('JOB DONE,Faru!')



	
			

