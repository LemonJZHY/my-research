from sympy import I,sign, symbols
from sympy import *

import math
import cmath
import numpy as np
import matplotlib.pyplot as plt
from sympy import lambdify
from scipy.optimize import fsolve


#####------------------------------------intra conductivity
def intra(w,u_c):
	T = 300 #temperature(K)
	e = 1.6021892e-19 #charge of electron(C)
	#g = 0.11e-3/6.582119e-16 #gama(eV转化成1/s)
	t = 0.5e-12 #(s)
	
	h =  6.626e-34 #Planck's constant(J.s)
	h_bar = h/2/math.pi ##reduced Planck's constant(J.s)
	kB = 1.380649e-23 #Boltzmann's constant(J/K)
	
	#h = 4.14125e-15 #Planck's constant(eV.s)
	#h_bar = 6.582119e-16 #reduced Planck's constant(eV.s)	
	#kB = 8.617e-5 #Boltzmann's constant(eV/K)
		
	conduc_intra1 = e**2*kB*T*(u_c/kB/T+2*cmath.log(1+cmath.exp(-u_c/kB/T)))
	conduc_intra2 = math.pi*h_bar**2*(w+I/t)
	conduc_intra = conduc_intra1/conduc_intra2*(I)
	intra_re = re(conduc_intra)
	intra_im = im(conduc_intra)
			
	return intra_re,intra_im
	
#####------------------------------------inter conductivity
def inter(w,u_c):
	T = 300 #temperature(K)
	e = 1.6021892e-19 #charge of electron(C)
	#g = 0.11e-3/6.582119e-16 #eV转化成1/s
	t = 0.5e-12 #(s)
	
	h =  6.626e-34 #Planck's constant(J.s)
	h_bar = h/2/math.pi ##reduced Planck's constant(J.s)
	kB = 1.380649e-23 #Boltzmann's constant(J/K)
	
	inter1 = 2*abs(u_c)-(w+I/t)*h_bar
	inter2 = 2*abs(u_c)+(w+I/t)*h_bar
	inter3 = cmath.log(inter1/inter2)
	inter4 = e**2/4/math.pi/h_bar*(I)
	inter_re = re(inter3*inter4)
	inter_im = im(inter3*inter4)
	
	return inter_re,inter_im

#####------------------------------------parameters	
T = 300 #temperature(K)
e = 1.6021892e-19 #charge of electron(C)
h = 6.626e-34 #Planck's constant(J.s)
h_bar = h/2/math.pi ##reduced Planck's constant(J.s)
kB = 1.380649e-23 #Boltzmann's constant(J/K)

m0 = 4*math.pi*1e-7 #magnetic permeability of vacuum [H/m]
e0 = 8.8541878176e-12 #electric permittivity of vacuum [F/m]
c0 = math.sqrt(1/(m0*e0)) #speed of light in vacuum [m/s]
re_v = 1 #relative constant of vacuum

con_mini = math.pi*e**2/2/h
print(con_mini)
print(cmath.log(-1))

#####------------------------------------input light source	
u_c = 0.15*1.60217733e-19 #eV转化成J
L0 = 4.95e-6 #wavelength(um转化成m)
print('Lamda =',L0,'m')

wrad = c0/L0*2*math.pi #(rad/s)
wHz = c0/L0 #(1/s)
weV = wHz*6.582119e-16 #(eV)
print('w =',wrad,'(rad/s)')
print('w =',wHz,'(1/s)')
print('w =',weV,'(eV)')

con_real = intra(wrad,u_c)[0]+inter(wrad,u_c)[0]
con_im = intra(wrad,u_c)[1]+inter(wrad,u_c)[1]
con = con_real+con_im*I
print('conductivity:',con)

k0 = wHz/c0
print('k0 =',k0,'(1/m)') #(1/m)

#####------------------------------------色散关系
a = [i for i in range(500,1000)] #波长5-10um
w1 = c0/(max(a)*1e-2*1e-6)*2*math.pi*6.582119e-16 #eV
w2 = c0/(min(a)*1e-2*1e-6)*2*math.pi*6.582119e-16 #eV
print(w1,w2)

n0 = math.sqrt(m0/e0)
t = 0.5e-9
f1 = open('q-w.txt','w', encoding='utf-8')
f2 = open('w-epsilon.txt','w', encoding='utf-8')
f3 = open('conductivity.txt','w', encoding='utf-8')
#f1.write('q w'+'\n')

uc = 0.15*1.60217733e-19 #eV转化成J
for i in a:
	L0 = i*1e-2*1e-6 #(1/m)
	wrad2 = c0/L0*2*math.pi #rad/s
	w = wrad2*6.582119e-16 #eV

	k_0 = wrad2/c0 #(1/m)
	con2_real = intra(wrad2,uc)[0]+inter(wrad2,uc)[0]
	con2_im = intra(wrad2,uc)[1]+inter(wrad2,uc)[1]
	con2 = con2_real+con2_im*I
	f3.write(str(i*1e-2)+' '+str(w)+' '+str(re(con2))+' '+str(im(con2))+' '+'\n')
	
	beta = k_0*cmath.sqrt(re_v-(2*re_v/n0/con2)**2) #(1/m)
	f1.write(str(re(beta*1e-10))+' '+str(w)+' '+str(i*1e-2)+' '+'\n')
	#print(re(beta*1e-10),i*1e-3)
	
	#relative dielectric constant
	epsilon = 1+I*con2/e0/wrad2/t
	f2.write(str(i*1e-2)+' '+str(w)+' '+str(re(epsilon))+' '+str(im(epsilon))+' '+'\n')	


print('end')	
