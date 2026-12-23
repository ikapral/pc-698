import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'axes.labelcolor':'#324251','text.color':'#182e40','xtick.color':'#465866','ytick.color':'#465866'})
o=np.loadtxt('orbits.csv',delimiter=',',skiprows=1)
s,f,c,L=np.loadtxt('ensemble.csv',delimiter=',',skiprows=1).T
fig,axs=plt.subplots(1,2,figsize=(12,4.7))
fig.subplots_adjust(left=.055,bottom=.21,top=.75,right=.98,wspace=.17)
for ax in axs:
    ax.set_axisbelow(True);ax.grid(axis='y',color='#dfe6ea');ax.tick_params(length=0,pad=6)
    ax.set_xlabel('Медленное время  s',labelpad=7)
a,b=axs
for v,color in [(2.38,'#ca542a'),(0,'#1b597d'),(2.4,'#14877d')]:
    x=o[o[:,0]==v];a.plot(x[:,1],x[:,4],label=('v = %g'%v).replace('.',','),color=color,lw=2)
a.set(xlim=(0,16),ylim=(0,6.65),xticks=range(0,17,4))
a.legend(ncol=3,frameon=False,loc='upper left',bbox_to_anchor=(-.01,1.17),handlelength=1.5,columnspacing=1.4)
b.plot(s,f,color='#1b597d',lw=2)
b.axhline(L[0],ls='--',color='#ca542a',lw=1.6)
b.set(xlim=(0,32),ylim=(0,max(f)*1.12),xticks=range(0,33,8))
b.text(.01,1.055,'Интеграл R по v от −12 до 12',transform=b.transAxes)
b.text(31,L[0]-1.35,'Предел  6,807',ha='right',color='#ad451d')
for ax,title in zip(axs,['Один резонанс возвращает энергию','В ансамбле колебания сглаживаются']):
    ax.text(0,1.275,title,fontsize=14,fontweight='bold',transform=ax.transAxes)
fig.text(.055,.035,'R — нормированное действие выходной моды. Кривые рассчитаны по предельному уравнению для одного канала.',fontsize=10,color='#465866')
for name,dpi in [('results19',180),('preview19',95)]:fig.savefig(name+'.png',dpi=dpi)

