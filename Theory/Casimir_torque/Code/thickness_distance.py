def calc_abc_from_line_2d(x0, y0, x1, y1):
    a = y0 - y1
    b = x1 - x0
    c = x0*y1 - x1*y0
    return a, b, c


def get_line_cross_point(line1, line2):
    # x1y1x2y2
    a0, b0, c0 = calc_abc_from_line_2d(*line1)
    a1, b1, c1 = calc_abc_from_line_2d(*line2)
    D = a0 * b1 - a1 * b0
    if D == 0:
        return None
    x = (b0 * c1 - b1 * c0) / D
    y = (a1 * c0 - a0 * c1) / D
    # print(x, y)
    return x, y

import math

t1 = [0 for l in range(10000000)]
t2 = [0 for l in range(10000000)]
t3 = [0 for l in range(10000000)]
zz1 = [0 for l in range(10000000)]
zz2 = [0 for l in range(10000000)]
zz3 = [0 for l in range(10000000)]

d = 5e-9 #悬浮板厚度，m
L = 100e-9  #悬浮板长，m
Ly = L #悬浮板宽，
z0 = 5e-9 #m，初始距离

if __name__ == '__main__':
	for n in range (0,21):
		theta = n*0.25
		f1 = open('z_theta'+'_'+str(theta)+'.txt','w', encoding='utf-8')
		#f1.write('thickness distance'+'\n')	
		a = math.radians(theta)
		x1 = -d/2*math.sin(a)-L/2*math.cos(a)
		z1 = d/2*math.cos(a)-L/2*math.sin(a)+d/2+z0
		x2 = -d/2*math.sin(a)+L/2*math.cos(a)
		z2 = d/2*math.cos(a)+L/2*math.sin(a)+d/2+z0
		x3 = d/2*math.sin(a)+L/2*math.cos(a)
		z3 = -d/2*math.cos(a)+L/2*math.sin(a)+d/2+z0
		x4 = d/2*math.sin(a)-L/2*math.cos(a)
		z4 = -d/2*math.cos(a)-L/2*math.sin(a)+d/2+z0
		b1 = math.sqrt((z2-z1)**2+(x2-x1)**2)
		b2 = math.sqrt((z3-z2)**2+(x3-x2)**2)
		#print(theta,a,b1,b2)
		print(x1,z1)
		#print(x2,z2)
		#print(x3,z3)
		print(x4,z4)
		# x1y1x2y2
		line1 = [x1,z1,x2,z2]
		line2 = [x2,z2,x3,z3]
		line3 = [x3,z3,x4,z4]
		line4 = [x4,z4,x1,z1]
		point1 = get_line_cross_point(line4, line1)
		point2 = get_line_cross_point(line1, line2)
		point3 = get_line_cross_point(line2, line3)
		point4 = get_line_cross_point(line3, line4)
		delta_x1 = point4[0]-point1[0]
		delta_x2 = point2[0]-point4[0]
		delta_x3 = point3[0]-point2[0]
		#d2 = d/math.cos(a)
		#print(delta_x1,delta_x2,delta_x3,d2)
		delta_n = 0.1e-9 #m,平行板的距离
		n1 = round(delta_x1/delta_n)
		n2 = round(delta_x2/delta_n)
		n3 = round(delta_x3/delta_n)
		print(n1,n2,n3)
		for i in range (0,n1):
			t1[i] = d*(i+1/2)/math.cos(a)/n1			
			zz1[i] = z1-(z1-z4)*(i+1/2)/n1
			f1.write(str(t1[i])+'  '+str(zz1[i])+'\n') #单位m			
			#print(i,t1[i],h1[i])
		for j in range (0,n2):
			t2[j] = d/math.cos(a)
			zz2[j] = z4+(z3-z4)*(j+1/2)/n2			
			f1.write(str(t2[j])+'  '+str(zz2[j])+'\n') #单位m
			#print(j,t1[j],h1[j])
		for k in range (0,n1):
			t3[k] = d*(n3-k-1/2)/math.cos(a)/n3
			zz3[k] = z2-(z2-z3)*(k+1/2)/n3			
			f1.write(str(t3[k])+'  '+str(zz3[k])+'\n') #单位m
			#print(k,t3[k],h3[k])
		
print ('Done!')					