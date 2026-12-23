import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
from transfer import limit
e=np.loadtxt('restricted.txt')[:,0]/1e14
e=e[abs(e)>1.e-7]
s,g,t,l,*Y=np.loadtxt('transfer.csv',delimiter=',',skiprows=1).T
Y=np.array(Y)
fig,(a,b)=plt.subplots(1,2,figsize=(12,5),gridspec_kw={'width_ratios':[1,1.25]})
dark='#173650';red='#bd4f24';teal='#087d75'
plt.rcParams.update({'text.color':dark})
fig.subplots_adjust(left=.085,right=.98,bottom=.2,top=.72,wspace=.31)
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dfe6ea')
    for sp in ax.spines.values():sp.set_visible(False)
    ax.tick_params(length=0,pad=6,colors='#405764')
a.set_yscale('symlog',linthresh=.0001,linscale=.65)
a.axhline(0,lw=1,color='#7b8b9b')
a.scatter(np.arange(1,122),e,c=np.where(e<0,red,teal),s=16,linewidths=0)
a.set(xticks=[1,30,60,90,121],xlim=(-2,124),ylim=(-.24,1.2))
a.set_yticks([-.1,-.01,-.001,0,.001,.01,.1,1],['−0,1','−0,01','−0,001','0','0,001','0,01','0,1','1'])
a.set_xlabel('Номер собственного значения',labelpad=9,color=dark)
a.text(0,1.25,'201 узел  ·  Кривизна на пространстве обмена',transform=a.transAxes,fontweight='bold',fontsize=12)
a.text(0,1.09,'89 отрицательных',transform=a.transAxes,color=red,fontsize=11)
a.text(.50,1.09,'32 положительных',transform=a.transAxes,color=teal,fontsize=11)
b.text(0,1.25,'3 узла  ·  Доля энергии в третьей моде',transform=b.transAxes,fontweight='bold',fontsize=12)
b.text(0,1.09,'Прямой расчёт при g = 0,01 и предельная формула',transform=b.transAxes,fontsize=11)
t0=np.linspace(0,65,601)
b.plot(t0,100*limit(t0)/3,color=dark,lw=2.1,label='Формула (5)')
for col,tun,style,desc in [(teal,1,'o','С компенсацией сдвига'),(red,0,'^','Без компенсации')]:
    k=np.where((g==.01)&(t==tun))[0][::25]
    b.scatter(s[k],100*Y[0,k]/3,marker=style,s=33,c=col,edgecolors='white',linewidths=.6,zorder=4,label=desc)
b.set(xlim=(0,65),ylim=(-.5,31),xticks=[0,15,30,45,60])
b.set_yticks([0,10,20,30],['0','10 %','20 %','30 %'])
b.set_xlabel('Медленное время  gt',labelpad=9,color=dark)
b.legend(loc='lower right',frameon=False,fontsize=9.6,labelcolor=dark)
fig.text(.04,.04,'Слева показан спектр ограничения B в симметричной логарифмической шкале. Справа обе начальные фазы равны нулю.',fontsize=10,color='#405764')
for name,dpi in [('figure20',180),('preview20',92)]:fig.savefig(name+'.png',dpi=dpi)

