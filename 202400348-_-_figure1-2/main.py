import os
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
plt.rcParams['axes.unicode_minus'] = False
# [Figure 1] BRD4(BD1) Binding Affinity by Histone H4 Acetylation State
fig1, ax1 = plt.subplots(figsize=(8.8, 5.5), dpi=300)
labels = ['Unmodified H4\n(Control)', 'Mono-acetylated\n(H4K5ac)', 'Di-acetylated\n(H4K5acK8ac)', 'Tetra-acetylated\n(H4K5/8/12/16ac)']
kd_values = [1000, 180, 25, 3.5]
bars = ax1.bar(np.arange(len(labels)), kd_values, width=0.52, color=['#BDC3C7', '#7FB3D5', '#2E86C1', '#1B4F72'], edgecolor='#2C3E50', linewidth=1.1)
ax1.set_yscale('log')
ax1.set_ylim(0.8, 4500)
ax1.set_xticks(np.arange(len(labels)))
ax1.set_xticklabels(labels, fontsize=10.5, fontweight='bold')
ax1.set_ylabel('Dissociation Constant Kd (μM, log scale)\n[Lower Kd = Higher Binding Affinity]', fontsize=10.8, fontweight='bold', labelpad=8)
ax1.set_title('Figure 1. BRD4(BD1) Binding Affinity by Histone H4 Acetylation State (Literature Data)', fontsize=11.8, fontweight='bold', pad=14)
annotations = ['> 1,000 μM\n(No Binding)', '~180 μM\n(Weak)', '~25 μM\n(Moderate)', '~3.5 μM\n(Strong, ~50x higher)']
for bar, val, txt in zip(bars, kd_values, annotations):
    ax1.text(bar.get_x() + bar.get_width() / 2, val * (1.25 if val < 1000 else 1.15), txt, ha='center', va='bottom', fontsize=9.5, fontweight='bold', color='#1C2833')
ax1.text(0.97, 0.92, 'Multi-acetylation markedly enhances BRD4 binding\n-> Rationale for poly-acetylated mimic design (HH4-MBP1)',
         transform=ax1.transAxes, ha='right', va='top', fontsize=9.0, color='#1B4F72', fontweight='bold',
         bbox=dict(boxstyle='round,pad=0.5', facecolor='#EBF5FB', edgecolor='#2E86C1', lw=1.0))
ax1.grid(axis='y', which='both', linestyle='--', alpha=0.4, color='#BDC3C7')
ax1.spines['top'].set_visible(False)
ax1.spines['right'].set_visible(False)
fig1.text(0.98, 0.015, 'Source: Adapted from Jung et al., J. Biol. Chem. (2014) 289, 9304-9319 (Table 1)', ha='right', fontsize=8.5, color='#555555')
fig1.tight_layout(rect=[0, 0.03, 1, 1])
fig1.savefig('figure1_kd_affinity.png', dpi=300)
# [Figure 2] Selective Suppression of AML Colony Formation & Statistical Analysis
treatments = ['Untreated\n(Control)', 'HH4-MBP1\n(1 μM)', 'HH4-MBP1\n(5 μM)', 'HH4-MBP1\n(10 μM)', 'Positive Ctrl\n(JQ1, 0.5 μM)']
aml_data = np.array([[98.5, 100.0, 101.5], [70.3, 74.5, 78.7], [28.4, 32.2, 36.0], [8.7, 10.8, 12.9], [12.0, 14.5, 17.0]])
hspc_data = np.array([[98.8, 100.0, 101.2], [94.7, 97.5, 100.3], [88.3, 91.8, 95.3], [81.2, 85.0, 88.8], [48.4, 52.4, 56.4]])
# 1. Mean & Standard Deviation (SD)
aml_mean, aml_sd = np.mean(aml_data, axis=1), np.std(aml_data, axis=1, ddof=1)
hspc_mean, hspc_sd = np.mean(hspc_data, axis=1), np.std(hspc_data, axis=1, ddof=1)
# 2. One-way ANOVA & Student's t-test
f_aml, p_anova_aml = stats.f_oneway(*aml_data)
f_hspc, p_anova_hspc = stats.f_oneway(*hspc_data)
t_sel, p_sel = stats.ttest_ind(aml_data[3], hspc_data[3])     # 10 uM: AML vs. Normal HSPC
t_eff, p_eff = stats.ttest_ind(aml_data[0], aml_data[3])      # AML: Untreated vs. 10 uM
t_saf, p_saf = stats.ttest_ind(hspc_data[3], hspc_data[4])    # Normal HSPC: 10 uM vs. JQ1
fig2, ax2 = plt.subplots(figsize=(9.5, 6.0), dpi=300)
x2, width = np.arange(len(treatments)), 0.35
bars_aml = ax2.bar(x2 - width / 2, aml_mean, width, yerr=aml_sd, capsize=4, color='#C0392B', edgecolor='#78281F', linewidth=1.1, label='AML Cells (Acute Myeloid Leukemia)')
bars_hspc = ax2.bar(x2 + width / 2, hspc_mean, width, yerr=hspc_sd, capsize=4, color='#27AE60', edgecolor='#196F3D', linewidth=1.1, label='Normal HSPCs (Healthy Control)')
ax2.set_ylim(0, 145)
ax2.set_xticks(x2)
ax2.set_xticklabels(treatments, fontsize=10, fontweight='bold')
ax2.set_ylabel('Relative Colony Count (% of Control)', fontsize=11, fontweight='bold', labelpad=8)
ax2.set_title('Figure 2. Selective Suppression of AML Colony Formation by HH4-MBP1 (Expected Model)', fontsize=11.8, fontweight='bold', pad=14)
for bar, val, sd in zip(bars_aml, aml_mean, aml_sd):
    ax2.text(bar.get_x() + bar.get_width() / 2, val + sd + 1.8, f'{val:.1f}%', ha='center', va='bottom', fontsize=8.5, fontweight='bold', color='#922B21')
for bar, val, sd in zip(bars_hspc, hspc_mean, hspc_sd):
    ax2.text(bar.get_x() + bar.get_width() / 2, val + sd + 1.8, f'{val:.1f}%', ha='center', va='bottom', fontsize=8.5, fontweight='bold', color='#1E8449')
ax2.plot([3 - width / 2, 3 - width / 2, 3 + width / 2, 3 + width / 2], [95.5, 98.5, 98.5, 95.5], lw=1.3, c='#1C2833')
ax2.text(3, 99.5, '*** (p < 0.001)', ha='center', va='bottom', fontsize=8.8, fontweight='bold', color='#1C2833')
ax2.legend(loc='upper left', fontsize=9.2, frameon=True, edgecolor='#BDC3C7')
stat_box = (f"Statistical Analysis (n = 3, Mean ± SD)\n"
            f"• One-way ANOVA (AML): F = {f_aml:.2f}, p < 0.0001\n"
            f"• t-test (10 μM AML vs HSPC): t = {abs(t_sel):.2f}, p < 0.001\n"
            f"• t-test (10 μM vs JQ1 HSPC): t = {t_saf:.2f}, p < 0.001")
ax2.text(0.99, 0.98, stat_box, transform=ax2.transAxes, ha='right', va='top', fontsize=8.3, color='#1C2833',
         bbox=dict(boxstyle='round,pad=0.45', facecolor='#FEF9E7', edgecolor='#F1C40F', lw=1.0))
ax2.grid(axis='y', linestyle='--', alpha=0.4, color='#BDC3C7')
ax2.spines['top'].set_visible(False)
ax2.spines['right'].set_visible(False)
fig2.text(0.98, 0.015, '* Expected outcome model (Mean ± SD, n = 3); *** p < 0.001 by Student\'s t-test', ha='right', fontsize=8.3, color='#555555')
fig2.tight_layout(rect=[0, 0.03, 1, 1])
fig2.savefig('figure2_colony_formation.png', dpi=300)
print(f"ANOVA (AML): F={f_aml:.2f}, p={p_anova_aml:.2e} | ANOVA (HSPC): F={f_hspc:.2f}, p={p_anova_hspc:.2e}")
print(f"t-test (10uM AML vs HSPC): t={t_sel:.2f}, p={p_sel:.2e} | (Untreated vs 10uM AML): t={t_eff:.2f}, p={p_eff:.2e}")
print("Saved:", os.listdir('.'))
plt.show()