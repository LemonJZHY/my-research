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
L0 = 10e-6 #wavelength(um转化成m)
print('Lamda =',L0,'m')

wHz = c0/L0*2*math.pi #(rad/s)
weV = wHz*6.582119e-16 #(eV)
print('w =',wHz,'w(Hz)')
print('w =',weV,'w(eV)')

#####------------------------------------conductivity compute
con_real = intra(wHz,u_c)[0]+inter(wHz,u_c)[0]
con_im = intra(wHz,u_c)[1]+inter(wHz,u_c)[1]
con = con_real+con_im*I
print('conductivity:',con)

k0 = wHz/c0
print('k0 =',k0,'(1/m)') #(1/m)

#####------------------------------------conductivity output
f1 = open('conductivity.txt','w', encoding='utf-8')
f1.write('meV intra_re intra_im inter_re inter_im'+'\n')
n = 50 #meV
m = 400 #meV
for i in range(n,m,2): #ueV	
	w = i*1e-3/6.582119e-16 #ueV转化成eV，再转化成1/s
	f1.write(str(i)+' '+str(intra(w,u_c)[0])+' '+str(intra(w,u_c)[1])+' '+str(inter(w,u_c)[0])+' '+str(inter(w,u_c)[1])+'\n')

#####------------------------------------欧拉公式展开，列方程组，分别求解实部和虚部
right = 2*I*e0*re_v*wHz/con
right_re = re(right)
right_im = im(right)
print('eq_right=',right_re,right_im*I)

def f_s(x,d):#对称
	a = float(x[0])
	b = float(x[1])
	return [
		a*(1-exp(-d*a)*cos(-d*b))+b*(exp(-d*a)*sin(-d*b))-right_re, 
		b*(1-exp(-d*a)*cos(-d*b))-a*(exp(-d*a)*sin(-d*b))-right_im
		]

def f_as(x,d):#反对称
	a = float(x[0])
	b = float(x[1])
	return [
		a*(1+exp(-d*a)*cos(-d*b))-b*(exp(-d*a)*sin(-d*b))-right_re, 
		b*(1+exp(-d*a)*cos(-d*b))+a*(exp(-d*a)*sin(-d*b))-right_im
		]
		
#####------------------------------------带入初始值
x0_s = [10000,10000]
x0_as = [100,100]
d = [i for i in range(5,41,1)]

#####------------------------------------对称
f2 = open('neff_s.txt','w', encoding='utf-8')
f2.write('d beta_s_re beta_s_im neff_s_re neff_s_im'+'\n')
print('对称 d gama beta neff_re neff_im')
for i in d:
	d2 = i*1e-9	
	gama_s = fsolve(f_s,x0_s,d2)
	beta_s = cmath.sqrt((gama_s[0]+I*gama_s[1])**2+k0**2)
	neff_s = beta_s/k0												
	print(i,gama_s,beta_s,re(neff_s),im(neff_s))
	f2.write(str(i)+' '+str(re(beta_s))+' '+str(im(beta_s))+' '+str(re(neff_s))+' '+str(im(neff_s))+'\n')

#####------------------------------------反对称
f3 = open('neff_as.txt','w', encoding='utf-8')
f3.write('d beta_as_re beta_as_im neff_as_re neff_as_im'+'\n')
print('反对称 d gama beta neff_re neff_im')
for i in d:
	d2 = i*1e-9	
	gama_as = fsolve(f_as,x0_as,d2)
	beta_as = cmath.sqrt((gama_as[0]+I*gama_as[1])**2+k0**2)
	neff_as = beta_as/k0											
	print(i,gama_as,beta_as,re(neff_as),im(neff_as))
	f3.write(str(i)+' '+str(re(beta_as))+' '+str(im(beta_as))+' '+str(re(neff_as))+' '+str(im(neff_as))+'\n')	

			
print('end')	
