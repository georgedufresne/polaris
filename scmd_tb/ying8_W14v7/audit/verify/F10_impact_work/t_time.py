import time, sys; sys.path.insert(0, '.')
t=time.time(); from f10lib import *; print('import', time.time()-t)
P="/dartfs-hpc/rc/lab/C/ChaboyerB/Isochrones_Only_July_10/28244/isos/isochrones_example.txt"
for fb, cl in [(0,False),(0.25,False),(0.25,True)]:
    t=time.time(); s=scmd(P,8.6,13.30,0.20,fb,1,cl); t1=time.time()-t; k=ks(OBS,s); print(fb,cl,len(s),round(k,4),'gen',round(t1,2),'tot',round(time.time()-t,2))
