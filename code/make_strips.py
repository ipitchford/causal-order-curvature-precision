"""Generate the exact schematic used in the marked-tip curvature proof."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

fig, ax = plt.subplots(figsize=(6.4, 3.55), layout='constrained')
ax.set(xlim=(-.075,1), ylim=(-.075,1), aspect='equal')
ax.axis('off')
for corner,w,h,colour in [((0,0),.42,.38,'#acc5c0'), ((0,.38),.42,.47,'#dfb584'),
                           ((.42,0),.46,.38,'#b5b0d0')]:
    ax.add_patch(Rectangle(corner,w,h,facecolor=colour,edgecolor='white',lw=1.6))
ax.annotate('',(.99,0),(-.015,0),arrowprops={'arrowstyle':'->','color':'#383740'})
ax.annotate('',(0,.99),(0,-.015),arrowprops={'arrowstyle':'->','color':'#383740'})
ax.text(.97,-.04,'$u$'); ax.text(-.055,.94,'$v$')
ax.scatter([0,.42,.88],[0,.85,.38],c='#272538',s=19,zorder=3)
ax.annotate('tip $x$',(0,0),xytext=(2,-12),textcoords='offset points')
ax.annotate('$a$',(.42,.85),xytext=(4,1),textcoords='offset points')
ax.annotate('$b$',(.88,.38),xytext=(4,1),textcoords='offset points')
for u,v,lab in [(.21,.18,'$D$'),(.21,.62,'$L$'),(.65,.18,'$J$')]:
    ax.text(u,v,lab,ha='center',va='center',fontsize=15,color='#2f293c')
fig.savefig('anchor-strips.pdf',bbox_inches='tight',pad_inches=.04)
