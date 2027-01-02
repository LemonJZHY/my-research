program main
implicit none

!fa otherk
!x0,y0,v,e,

integer :: i,id,natom,j
character(len=6)::stri,strj,strid
character(len=20)::strux,struy
real :: x0,y0,v,vk,e,pi,fa,otherk,k1,k2,r
real :: tx,ty,x,y,ux,uy,si
x0=103.191
y0=153.846
v=0.44
vk=(3-v)/(1+v)
e=208.9
pi=3.1415926
fa=0*pi/180
otherk=3.06
k1=sin(fa)*otherk/1000
k2=cos(fa)*otherk/1000

open(10,file='zz-outer.xyz')
open(100,file='displacement-x.data')
open(1000,file='displacement-y.data')
open(10000,file='set.data')

read(10,*) natom
read(10,*)

do i=1,natom
 j=i+natom
 read(10,*) id,tx,ty
 x=tx-x0
 y=ty-y0
 r=sqrt(x**2+y**2)
 si=atan2(y,x)
 ux=((1+v)/e)*(sqrt(r/2/pi))*(k1*cos(si/2)*(vk-1+2*(sin(si/2))**2) &
+k2*sin(si/2)*(vk+1+2*cos(si/2)**2))*100
 uy=((1+v)/e)*(sqrt(r/2/pi))*(k1*sin(si/2)*(vk+1-2*(cos(si/2))**2) &
-k2*cos(si/2)*(vk-1-2*(sin(si/2))**2))*100

 write(stri,'(i6)')i
 write(strj,'(i6)')j
 write(strid,'(i6)')id
 write(strux,'(f20.8)')ux
 write(struy,'(f20.8)')uy

write(100,*) 'variable',stri,' atom ','"','x','[',trim(adjustl(strid)),']+(',trim(adjustl(strux)),')"'
write(1000,*) 'variable',strj,' atom ','"','y','[',trim(adjustl(strid)),']+(',trim(adjustl(struy)),')"'
write(10000,*) 'set atom',strid,' x ','v_',adjustl(stri),' y ','v_',adjustl(strj),'z 0'

end do
 
write(*,*)'Job done,sir!'
end
