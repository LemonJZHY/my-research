import math
from sympy import *
import cmath
from sympy import I,sign, symbols

#####------------------------------------intra conductivity
def intra(w,u_c):
	T = 300 #temperature(K)
	e = 1.6021892e-19 #charge of electron(C)
	g = 0.11e-3/6.582119e-16 #gama(eV转化成1/s)
	
	h =  6.626e-34 #Planck's constant(J.s)
	h_bar = h/2/math.pi ##reduced Planck's constant(J.s)
	kB = 1.380649e-23 #Boltzmann's constant(J/K)
	
	#h = 4.14125e-15 #Planck's constant(eV.s)
	#h_bar = 6.582119e-16 #reduced Planck's constant(eV.s)	
	#kB = 8.617e-5 #Boltzmann's constant(eV/K)
		
	#t = 0.5e-12 #relaxation time(ps转化成s)
	#g = 1/2*t
	conduc_intra1 = e**2*kB*T*(u_c/kB/T+2*cmath.log(1+cmath.exp(-u_c/kB/T)))
	conduc_intra2 = math.pi*h_bar**2*(w-2*g*I)
	conduc_intra = conduc_intra1/conduc_intra2*(-I)
	intra_re = re(conduc_intra)
	intra_im = im(conduc_intra)
			
	return intra_re,intra_im
	
#####------------------------------------inter conductivity
def inter(w,u_c):
	T = 300 #temperature(K)
	e = 1.6021892e-19 #charge of electron(C)
	g = 0.11e-3/6.582119e-16 #eV转化成1/s
	
	h =  6.626e-34 #Planck's constant(J.s)
	h_bar = h/2/math.pi ##reduced Planck's constant(J.s)
	kB = 1.380649e-23 #Boltzmann's constant(J/K)
	
	inter1 = 2*abs(u_c)-(w-2*g*I)*h_bar
	inter2 = 2*abs(u_c)+(w-2*g*I)*h_bar
	inter3 = cmath.log(inter1/inter2)
	inter4 = e**2/4/math.pi/h_bar*(-I)
	inter_re = re(inter3*inter4)
	inter_im = im(inter3*inter4)
	
	return inter_re,inter_im

#####------------------------------------conductivity output	
T = 300 #temperature(K)
e = 1.6021892e-19 #charge of electron(C)
h = 6.626e-34 #Planck's constant(J.s)
h_bar = h/2/math.pi ##reduced Planck's constant(J.s)
kB = 1.380649e-23 #Boltzmann's constant(J/K)

con_mini = math.pi*e**2/2/h
print(con_mini)
print(cmath.log(-1))

#####------------------conductivity output by changing w
#Fig.2
f1 = open('Fig2.txt','w', encoding='utf-8')
f1.write('w(ueV) conductivity_sum_real conductivity_sum_imaginary'+'\n')
u_c = 0
for i in range (10,10000,10):
	weV = i*1e-6 #eV
	w = weV/6.582119e-16 #eV转化成1/s
	real = intra(w,u_c)[0]+inter(w,u_c)[0]
	imagi = intra(w,u_c)[1]+inter(w,u_c)[1]
	#print(i,real,imagi)
	f1.write(str(i)+' '+str(real)+' '+str(imagi)+'\n')

#Fig.8	
#f3 = open('Fig8.txt','w', encoding='utf-8')
#f3.write('w(eV) conductivity_sum_real conductivity_sum_imaginary'+'\n')
#u_c = 0.1*1.6e-19 #eV转化成J
#weV1 = int(0.000001*1e6) #(ueV)
#weV2 = int(0.5*1e6) #(ueV)
#for i in range (weV1,weV2,100):
	#weV = i*1e-6 #eV
	#w = weV/6.582119e-16 #eV转化成1/s
	#real = (intra(w,u_c)[0]+inter(w,u_c)[0])/con_mini
	#imagi = (intra(w,u_c)[1]+inter(w,u_c)[1])/con_mini
	#print(i,real,imagi)
	#f3.write(str(weV)+' '+str(real)+' '+str(imagi)+'\n')

#####------------------conductivity output by changing uc
f2 = open('Fig3.txt','w', encoding='utf-8')
n = 200
weV = 6.58e-6 #eV
w = weV/6.582119e-16 #eV转化成1/s
for i in range (-n,n+1):
	u_c = i/n*1.6e-19 #eV转化成J
	u_c2 = i/n #eV
	intra_re = intra(w,u_c)[0]/con_mini
	intra_im = -intra(w,u_c)[1]/con_mini
	inter_re = inter(w,u_c)[0]/con_mini
	inter_im = inter(w,u_c)[1]/con_mini
	print(intra_re,intra_im,inter_re,inter_im)
	f2.write(str(u_c2)+' '+str(intra_re)+' '+str(intra_im)+' '+str(inter_re)+' '+str(inter_im)+'\n')

