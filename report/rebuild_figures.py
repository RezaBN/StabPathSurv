import pandas as pd,numpy as np,zipfile,io,re,pathlib,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from matplotlib.patches import FancyBboxPatch
p=pathlib.Path(__file__).resolve().parent; s=p/'supplement'; f=p/'figures'; f.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#233447','text.color':'#233447','axes.titlesize':12,'figure.dpi':160,'savefig.dpi':220})
navy='#203a55'; teal='#147d80'; gold='#b67528'; grey='#8b9aa6'; red='#b45c52'
def save(fig,n):
 fig.savefig(f/(n+'.png'),bbox_inches='tight',facecolor='white');fig.savefig(f/(n+'.pdf'),bbox_inches='tight',facecolor='white');plt.close(fig)
d=pd.read_csv(s/'S02_scenarios_summary.csv')
e3=pd.read_csv(s/'S10_transfer_v3_external.csv')
a=d.pivot(index='model',columns='scenario',values='mean_cindex').reindex(['cox','rsf','deepsurv','pathway_mlp','fixed_gnn','adaptive_gnn']);fig,ax=plt.subplots(figsize=(8,3.8)); x=np.arange(len(a));
for j,(n,c) in enumerate(zip(['clinical','genomic','multimodal'],[grey,teal,navy])): ax.bar(x+(j-1)*.25,a[n]-.5,bottom=.5,width=.23,label=n.title(),color=c)
ax.set_xticks(x,['Cox','RSF','DeepSurv','Pathway MLP','Fixed GNN','Adaptive GNN'],rotation=15,ha='right'); ax.set_ylim(.5,.62);ax.set_ylabel('Mean Harrell C');ax.legend(frameon=False,ncol=3,loc='upper left');ax.grid(axis='y',alpha=.15);save(fig,'F02_scenarios')
# Figure 1 research roadmap
fig,ax=plt.subplots(figsize=(8.4,4.2));ax.axis('off'); labels=[('01  Baselines','Stage-inclusive; then\nmatched 3 scenarios'),('02  Genomic search','Stable Cox, dual MLP,\nepoch/seed studies'),('03  Transfer v1','Assay mismatch; ranks;\nnear-constant risks'),('04  Transfer v2','Relative views; recover\nexternal signal'),('05  CASR-Surv v3','Bagging, constrained IBS,\nfusion and shrinkage'),('06  Freeze','Independent confirmation\nnot yet performed')]; coords=[(.02,.58),(.35,.58),(.68,.58),(.68,.08),(.35,.08),(.02,.08)]
for i,((title,body),(x,y)) in enumerate(zip(labels,coords)):
 ax.add_patch(FancyBboxPatch((x,y),.30,.30,boxstyle='round,pad=0.012,rounding_size=.02',fc='#edf4f5' if i<5 else '#fff4e5',ec=teal if i<5 else gold,lw=1.2));ax.text(x+.015,y+.22,title,weight='bold',fontsize=11);ax.text(x+.015,y+.07,body,fontsize=9.4,linespacing=1.4)
 if i in [0,1]: ax.annotate('',(x+.33,y+.15),(x+.305,y+.15),arrowprops={'arrowstyle':'->','color':grey})
 if i in [3,4]: ax.annotate('',(x-.027,y+.15),(x-.002,y+.15),arrowprops={'arrowstyle':'->','color':grey})
 if i==2:ax.annotate('',(x+.15,.39),(x+.15,.565),arrowprops={'arrowstyle':'->','color':grey})
ax.set_xlim(0,1);ax.set_ylim(0,1);save(fig,'F01_roadmap')
# figure 3 v1 collapse and recovery, risk SD & C
fig,axs=plt.subplots(1,2,figsize=(8,3.3));labs=['v1 masked','v2 primary','v3 primary','v3 bagged gene']; c=[.47549,.605983,.593336,.593336];sd=[.1775,4.3538,2.5032,3.3375];colors=[grey,navy,gold,teal];
for ax,vs,title in zip(axs,[c,sd],['External discrimination','Between-patient 3-year risk SD (pp)']):
 ax.barh(labs[::-1],vs[::-1],color=colors[::-1]);ax.set_title(title,loc='left');ax.grid(axis='x',alpha=.16)
 for i,v in enumerate(vs[::-1]):ax.text(v+(0.005 if ax==axs[0] else .06),i,f'{v:.3f}',va='center',fontsize=9)
axs[0].set_xlim(.4,.68);axs[0].axvline(.5,ls='--',c=grey);axs[1].set_xlim(0,5.3);fig.tight_layout();save(fig,'F03_transfer')
# figure 4 internal vs external c, v3
cv=pd.read_csv(s/'S08_transfer_v3_internal.csv')
a=cv.merge(e3,on='arm',suffixes=('_int','_ext')); fig,ax=plt.subplots(figsize=(8,4.3));x=np.arange(len(a));ax.bar(x-.18,a.c_int-.5,bottom=.5,width=.35,color=navy,label='TCGA internal');ax.bar(x+.18,a.c_ext-.5,bottom=.5,width=.35,color=teal,label='AC-ICAM exploratory');ax.set_xticks(x,[x.split('_')[0] for x in a.arm]);ax.set_ylim(.5,.65);ax.set_ylabel('Harrell C');ax.legend(frameon=False,ncol=2);ax.axhline(.58,ls='--',color=gold,lw=1);ax.grid(axis='y',alpha=.15);save(fig,'F04_v3_discrimination')
# fig5 external intervals
fig,axs=plt.subplots(1,2,figsize=(9,4.3),sharey=True); a=e3.iloc[1:].copy();y=np.arange(len(a))[::-1];labs=[x.split('_')[0] for x in a.arm];
for ax,x,lo,hi,zero,title in [(axs[0],a.c,a.c_low,a.c_high,.5,'Harrell C'),(axs[1],100*a.skill,100*a.skill_low,100*a.skill_high,0,'Brier skill (%)')]:
 ax.errorbar(x,y,xerr=[x-lo,hi-x],fmt='o',color=teal,capsize=3);ax.axvline(zero,ls='--',color=grey);ax.set_title(title,loc='left');ax.grid(axis='x',alpha=.15);ax.set_yticks(y,labs)
axs[1].axvline(2,ls=':',color=gold);fig.tight_layout();save(fig,'F05_external_intervals')
# fig6 calibration
fig,ax=plt.subplots(figsize=(7.8,3.8)); h=[1,2,3];cal={'Observed KM':[.881983,.807043,.734986],'B1 original gene':[.924164,.873781,.832972],'M3 bagged gene':[.902394,.847752,.795957],'M7 CASR-Surv':[.900549,.843251,.791477],'B0 training KM':[.895011,.829750,.778035],'M4 bagged multiview':[.890863,.831183,.774774]};
for (n,vs),c in zip(cal.items(),['#17202a',gold,teal,navy,grey,red]):ax.plot(h,vs,'o-',label=n,color=c,lw=2 if n=='Observed KM' else 1.4)
ax.set_xticks(h);ax.set_xlabel('Years');ax.set_ylabel('Survival probability');ax.yaxis.set_major_formatter(PercentFormatter(1));ax.legend(frameon=False,ncol=2,fontsize=8);ax.grid(alpha=.15);save(fig,'F06_calibration')
# fig7 stress robustness
st=pd.read_csv(s/'S12_transfer_v3_stress.csv'); fig,axs=plt.subplots(1,2,figsize=(9,3.7)); sc=['clean','missing_10pct','missing_20pct','missing_35pct'];
for arm,c,n in [('B1_original_B3',gold,'Original rank gene'),('M3_bagged_gene',teal,'Bagged gene'),('M7_CASR_Surv',navy,'CASR-Surv')]:
 a=st[st.arm==arm].set_index('scenario');axs[0].plot([0,10,20,35],a.loc[sc,'c'].astype(float),'o-',label=n,color=c);axs[1].plot([0,1],a.loc[['clean','gene_specific_shift'],'ibs'].astype(float),'o-',label=n,color=c)
axs[0].set(xlabel='Randomly omitted genes (%)',ylabel='Mean Harrell C',ylim=(.53,.62));axs[1].set_xticks([0,1],['Clean','Gene-specific shift']);axs[1].set_ylabel('Mean IBS');axs[0].legend(frameon=False,fontsize=8);[a.grid(alpha=.15) for a in axs];fig.tight_layout();save(fig,'F07_robustness')
# fig8 actual architecture
fig,ax=plt.subplots(figsize=(8.1,3.6));ax.axis('off');nodes=[(.02,.58,.25,.25,'Patient ranks','10,490 genes'),(.36,.58,.29,.25,'30 Cox members','Bootstrap + reselection'),(.74,.58,.24,.25,'M3 = M6','Average survival'),(.74,.12,.24,.25,'M7','75% M3 + 25% KM'),(.36,.12,.29,.25,'Training KM','Population curve'),(.02,.12,.25,.25,'Multi-view branch','Final fusion weight = 0')];
for i,(x,y,w,h,t,b) in enumerate(nodes):ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.012',fc='#edf4f5' if i!=5 else '#f1f1f1',ec=teal if i!=5 else grey));ax.text(x+w/2,y+.16,t,ha='center',weight='bold',fontsize=10);ax.text(x+w/2,y+.065,b,ha='center',fontsize=8.5)
for a,b in [((.27,.705),(.36,.705)),((.65,.705),(.74,.705)),((.86,.58),(.86,.37)),((.65,.245),(.74,.245))]:ax.annotate('',b,a,arrowprops={'arrowstyle':'->','color':navy,'lw':1.4})
ax.text(.5,.01,'Frozen final parameters: ridge λ = 30; gene weight w = 1; individualization α = 0.75',ha='center',fontsize=9);ax.set_xlim(0,1);ax.set_ylim(0,1);save(fig,'F08_architecture')
