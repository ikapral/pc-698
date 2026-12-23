from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
a=np.loadtxt('events.csv',delimiter=',',skiprows=1)
d=np.loadtxt('period.csv',delimiter=',',skiprows=1)
rows=[]
for g in [.02,.01,.005,.0025]:
    z=a[(a[:,0]==g)&(a[:,3]==.02)]
    t=z[:,8::2]
    base=t[:,-1]-t[:,0]-8*z[:,4]
    measured=t[:,-1]-t[:,0]-8*(t[:,1]-t[:,0])
    rows.append([g,max(abs(base)),max(abs(measured)),np.mean(abs(base)),np.mean(abs(measured))])
np.savetxt('forecast.csv',rows,delimiter=',',header='g,max_base,max_first,mean_base,mean_first',comments='')
print('g, max error using leading period, max error using first observed period')
print(np.array(rows)[:,:3])
c1,c2,ink='#175482','#b34b27','#182f43'
fig,(x,y)=plt.subplots(1,2,figsize=(12,5))
fig.subplots_adjust(left=.065,right=.985,wspace=.25,top=.75,bottom=.23)
for ax in [x,y]:
    ax.grid(axis='y',color='#dfe6ea');ax.set_axisbelow(True)
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(colors='#405764',length=0,pad=6)
x.text(0,1.27,'Два последовательных периода',transform=x.transAxes,fontsize=14,color=ink,fontweight='bold')
x.text(0,1.11,'Точки для 4 пар фаз и 3 расстроек при g = 0,02',transform=x.transAxes,fontsize=10,color=ink)
s=a[(a[:,0]==.02)&(a[:,3]==.02)]
p=np.diff(s[:,8::2],axis=1)
x.plot([73,102],[73,102],lw=1,c='#728397',ls='--')
x.scatter(p[:,0],p[:,1],s=46,facecolors='none',edgecolors=c1,lw=1.5)
x.set(xlim=(73,102),ylim=(73,102),xticks=[75,80,85,90,95,100],yticks=[75,80,85,90,95,100])
x.set_xlabel('Первый период',labelpad=7,color=ink);x.set_ylabel('Второй период',color=ink)
x.text(.04,.86,'Близкие точки перекрываются',transform=x.transAxes,color='#405764',fontsize=9)
y.text(0,1.27,'Ошибка прогноза восьмого возврата',transform=y.transAxes,fontsize=14,color=ink,fontweight='bold')
y.text(0,1.11,'Максимум по тем же 12 начальным условиям',transform=y.transAxes,fontsize=10,color=ink)
q=np.arange(4);r=np.array(rows)
for offset,col,num,name in [(-.18,c2,1,'Ведущая формула'),(.18,c1,2,'Измерен первый период')]:
    bars=y.bar(q+offset,r[:,num],width=.34,color=col,label=name)
    y.bar_label(bars,labels=[('%.3g'%v).replace('.',',') for v in r[:,num]],padding=3,fontsize=9,color=ink)
y.set(xticks=q,xticklabels=['0,02','0,01','0,005','0,0025'],ylim=(0,8.35),yticks=[0,2,4,6,8])
y.legend(frameon=False,loc='upper right',labelcolor=ink,fontsize=10)
y.set_xlabel('Нелинейность  g',labelpad=7,color=ink)
fig.text(.065,.04,'Исходные уравнения трёх узлов. Время в единицах s = gt. Прогноз строится от первого входа, измеренный период включает первый цикл.',color='#405764',fontsize=9.7)
for title,dpi in [('figure22',180),('preview22',92)]:fig.savefig(title+'.png',dpi=dpi)

