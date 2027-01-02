# 程序说明：这个脚本可以对所有的参数都进行改变，epision_l,m,r和miu_l,m,r以及两块板中间介质
# 是否为真空都可以进行调整
# 两块一定厚度的板,涂层和基底，甚至悬浮层厚度都可以改变
import codecs
import math
from math import exp

import numpy as np
from scipy.integrate import quad

c_speed = 3.0e8 #光速
temp = 293.15 # 293.15 #温度#0.159
pi = 3.1415926 
k = 8.617e-5 #玻尔兹曼常数inunitof eVperK
h_bar = 6.582119e-16 #普朗克常量
# a1 = 20e-9 #涂层厚度  
# a2 = 100e-9  #基底厚度
#b1 = 1000e-9 #悬浮板厚度1000nm
#b1 = 1000e-9

# 第一种材料的介常数
f = codecs.open('au_sci.txt', mode='r', encoding='utf-8')  # 打开txt文件，以‘utf-8’编码读取
line = f.readline()  # 以行的形式进行读取文件
d1 = list()
e1 = list()
while line: 
    a = line.split('\t')
    b = a[0]
    # print(b)
    d1.append(b)  # d是第一列的数据
    c = a[1]  # 这是选取第二列的数据
    e1.append(c)
    line = f.readline()
f.close()
d1 = [float(x) for x in d1]
# print(len(d))
e1 = [float(x) for x in e1]
# print(len(e))

# 第二种材料的介电常数
f = codecs.open('teflon_sci.txt', mode='r', encoding='utf-8')  # 打开txt文件，以‘utf-8’编码读取
#teflon.txt是science的数据
line = f.readline()  # 以行的形式进行读取文件
d2 = list()
e2 = list()
while line:
    a = line.split('\t')
    b = a[0]
    # print(b)
    d2.append(b)  # d是第一列的数据
    c = a[1]  # 这是选取第二列的数据
    e2.append(c)
    line = f.readline()
f.close()
d2 = [float(x) for x in d2]
# print(len(d))
e2 = [float(x) for x in e2]
# print(len(e))

# 第三种材料的介电常数
f = codecs.open('ethanol_sci.txt', mode='r', encoding='utf-8')  # 打开txt文件，以‘utf-8’编码读取
line = f.readline()  # 以行的形式进行读取文件
d3 = list()
e3 = list()
while line:
    a = line.split('\t')
    b = a[0]
    # print(b)
    d3.append(b)  # d是第一列的数据
    c = a[1]  # 这是选取第二列的数据
    e3.append(c)
    line = f.readline()
f.close()
d3 = [float(x) for x in d3]
# print(len(d))
e3 = [float(x) for x in e3]
# print(len(e))
xi = list(np.arange(0, 31, 0.05428))
# 积分公式
v = list()
vv = list()
vvv = list()
#ll = list(np.arange(1e-9, 100e-9, 1e-9))  #间距
#print(ll)
a = list(np.arange(10e-9, 20e-9, 10e-9))  #涂层厚度
#print(a)
b = list(np.arange(100e-9, 200e-9, 100e-9))   #基底厚度
#print(b)
        
outputb = open('minsites_well.txt','w', encoding='utf-8')

#test
#t=[1000e-9 for i in range(0,99)] #悬浮板厚度
#h=list(np.arange(1e-9, 100e-9, 1e-9)) #不同厚度涂层对应间距

#read the thickness and distance
#calculate the count of lines

Lx = 1e-4 #um,delta_x=0.1A
Ly = 0.1 #um
f2 = open('Sum_E(eV).txt','w', encoding='utf-8')

for n in range(0,21):
    theta = n*0.25
    f1='z_theta_'+str(theta)+'.txt'
    line_count = sum(1 for i in open(f1))
    lines = open(f1).readlines()    	
    t = [0 for i in range(line_count)]
    h = [0 for i in range(line_count)]
    for i in range(0,line_count):
        (tmp1,tmp2) = lines[i].split()
        t[i] = float(tmp1)
        h[i] = float(tmp2)
    for a1 in a:
        for a2 in b:
            for (b1,d) in zip(t,h):       	             
                for (i4, j1, j2, j3) in zip(xi, e1, e2, e3):                            	
                    def g(x):
                        epision_a1 = j2  #涂层介电
                        epision_a2 = j1  #基底介电
                        epision_a = j3
                        epision_m = j3
                        epision_b1 = j1       #等于j1为势井构型,等于j2为势垒构型
                        epision_b = j3                    
                        x_a1 = math.sqrt((x ** 2 + (2 * d * i4 / c_speed) ** 2 * (epision_a1 - epision_m)))
                        x_a2 = math.sqrt((x ** 2 + (2 * d * i4 / c_speed) ** 2 * (epision_a2 - epision_m)))
                        x_a = math.sqrt((x ** 2 + (2 * d * i4 / c_speed) ** 2 * (epision_a - epision_m)))
                        x_m = x
                        x_b1 = math.sqrt((x ** 2 + (2 * d * i4 / c_speed) ** 2 * (epision_b1 - epision_m)))
                        x_b = math.sqrt((x ** 2 + (2 * d * i4 / c_speed) ** 2 * (epision_b - epision_m)))
                        delta_a1m = (x_m * epision_a1 - x_a1 * epision_m) / (x_m * epision_a1 + x_a1 * epision_m)
                        delta_a2a1 = (x_a1 * epision_a2 - x_a2 * epision_a1) / (x_a1 * epision_a2 + x_a2 * epision_a1)
                        delta_aa2 = (x_a2 * epision_a - x_a * epision_a2) / (x_a2 * epision_a + x_a * epision_a2)
                        delta_b1m = (x_m * epision_b1 - x_b1 * epision_m) / (x_m * epision_b1 + x_b1 * epision_m)
                        delta_bb1 = (x_b1 * epision_b - x_b * epision_b1) / (x_b1 * epision_b + x_b * epision_b1)
                        delta_aa1_eff = (delta_aa2 * exp(-x_a2 * a2 / d) + delta_a2a1) / (
                                1 + delta_aa2 * delta_a2a1 * exp(-x_a2 * a2 / d))
                        delta_am_eff = (delta_aa1_eff * exp(-x_a1 * a1 / d) + delta_a1m) / (
                                1 + delta_aa1_eff * delta_a1m * exp(-x_a1 * a1 / d))
                        delta_bm_eff = (delta_bb1 * exp(-x_b1 * b1 / d) + delta_b1m) / (
                                1 + delta_bb1 * delta_b1m * exp(-x_b1 * b1 / d))
                        if i4 == 0:
                            h = 0.5 * x * np.log(
                                (1 - delta_am_eff * delta_bm_eff * exp(-x)))
                        else:
                            h = x * np.log(
                                (1 - delta_am_eff * delta_bm_eff * exp(-x)))
                        m = k * temp / (8 * pi * (d ** 2)) * h
                        return m
                    epison_m1 = j3
                    rn = 2.0 * math.sqrt(epison_m1) * np.mat(d) * i4 / c_speed
                    v1 = quad(g, rn, np.inf)
                    v.append(v1)
                # print(v)
                for u in v:
                    vv.append(u[0])
                # print(vv)
                # print(len(v))
                # print(len(vv))
                v2 = sum([i for i in vv]) / 1.0e12
                print(v2)
                v = list()
                vv = list()
                vvv.append(v2) #energy(eV/um2)

            #print(a1, a2, min(vvv), vvv.index(min(vvv)))
            
            output = open('well_theta'+str(theta)+'_Teflon'+str(round(a1*1e9))+'_Substrate'+str(round(a2*1e9))+'.txt','w', encoding='utf-8')
            for (thickness,distance,energy) in zip(t,h,vvv):
                output.write(str(thickness*1e9)+'  '+str(distance*1e9)+'  '+str(energy))  #write函数不能写int类型的参数，所以使用str()转化
                output.write('\n')    #写完一行立马换行
            output.close()
            
            Esum = sum(vvv)*Lx*Ly #eV
            print(Esum)            	
            f2.write(str(theta)+'  '+str(Esum)+'\n')    #写完一行立马换行            	            	
                        
            indexmin=vvv.index(min(vvv))
            criticald= 1e-9 + indexmin * 5e-10 
            outputb.write(str(a1)+' '+str(a2)+' '+ str(min(vvv))+'  '+str(criticald))
            outputb.write('\n')    #写完一行立马换行
            
            vvv = list()		  

        
outputb.close()

print ('Done!')