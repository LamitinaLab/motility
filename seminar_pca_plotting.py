'''Presentation plots using unchanged PCA and ellipse calculations.'''
import numpy as np
import matplotlib.pyplot as plt
try:
    from adjustText import adjust_text
except ImportError:
    adjust_text = None
LABELS={'PC1':'PC1 \N{EN DASH} Overall activity (48%)','PC2':'PC2 \N{EN DASH} Wave structure (22%)','PC3':'PC3 \N{EN DASH} Wave persistence (14%)'}

def save_seminar_pca_figures(scores,centroids,genotypes,colors,add_ellipse,outdir):
    lo,hi=scores.PC1.min(),scores.PC1.max(); span=hi-lo
    xlim=(lo-.045*span,hi+.045*span)
    def panel(ax,ypc,animals):
        texts=[]; yspan=np.ptp(scores[ypc].to_numpy(float))
        for g in genotypes:
            group=scores.loc[scores.genotype.astype(str).eq(g)]; color=colors[g]
            add_ellipse(ax,group,'PC1',ypc,color)
            if animals:
                ax.scatter(group.PC1,group[ypc],s=15,alpha=.12,color=color,
                           edgecolors='none',linewidths=0,rasterized=True,zorder=2)
            c=centroids.loc[g]; ref=g=='Kalb_N2'
            ax.scatter(c.mean_PC1,c[f'mean_{ypc}'],s=205 if ref else 165,
                       color=color,edgecolor='black',linewidth=2.4 if ref else 1.6,zorder=5)
            texts.append(ax.text(c.mean_PC1,c[f'mean_{ypc}'],'N2' if ref else g,
                fontsize=14,fontweight='semibold',ha='left',va='bottom',zorder=6,
                bbox=dict(boxstyle='round,pad=0.14',facecolor='white',edgecolor='none',alpha=.78)))

        ax.axhline(0,color='.62',lw=.8,zorder=0); ax.axvline(0,color='.62',lw=.8,zorder=0)
        ax.set(
            xlim=xlim if animals else (-3, 3),
            xlabel=LABELS['PC1'],
            ylabel=LABELS[ypc]
        )
        ax.xaxis.label.set_size(16); ax.yaxis.label.set_size(16)
        ax.xaxis.labelpad=9; ax.yaxis.labelpad=9
        ax.tick_params(axis='both',labelsize=13,length=4,width=.8)
        ax.set_facecolor('white'); ax.set_axisbelow(True); ax.grid(color='.91',lw=.65)
        ax.margins(y=.055)
        for spine in ax.spines.values(): spine.set(color='.72',linewidth=.8)
        if adjust_text:
            adjust_text(
                texts, ax=ax,
                expand=(1.12, 1.20),
                force_text=(.35, .55),
                force_static=(.15, .25),
                max_move=(25, 25),
                arrowprops=dict(
                    arrowstyle='-', color='.45',
                    lw=.65, alpha=.8
                )
            )
        else:
            for text in texts:
                x, y = text.get_position()
                text.set_position((x+.035*span, y+.018*yspan))
    def save(stem,animals):
        with plt.rc_context({'figure.facecolor':'white','savefig.facecolor':'white','font.family':'sans-serif'}):
            fig,axes=plt.subplots(
                1, 2,
                figsize=(14, 6) if animals else (10, 5.5),
                sharex=True
            )
            for ax,ypc in zip(axes,('PC2','PC3')): panel(ax,ypc,animals)
            if not animals:
                for ax in axes:
                    ax.set_xlabel('')

                fig.supxlabel(LABELS['PC1'], fontsize=16, y=.025)

                fig.subplots_adjust(
                    left=.095,
                    right=.985,
                    bottom=.15,
                    top=.98,
                    wspace=.23
                )
            else:
                fig.subplots_adjust(
                    left=.075,
                    right=.992,
                    bottom=.155,
                    top=.985,
                    wspace=.20
                )
            for ext in ('png','svg','pdf'):
                fig.savefig(outdir/f'{stem}.{ext}',**({'dpi':300} if ext=='png' else {}))
            plt.show()
    save('multivariate_motility_pca_seminar',True)
    save('multivariate_motility_pca_seminar_centroids_only',False)
