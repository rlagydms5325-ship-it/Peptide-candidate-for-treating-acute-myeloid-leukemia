import numpy as np
import matplotlib.pyplot as plt

models = [
    'Reference Complex\n(3UVW: H4K5acK8ac)',
    '1st De Novo Candidate\n(RFD3orig)',
    'Sequence Redesign\n(MPNN1)'
]
ptm_scores = [0.94, 0.82, 0.75]
iptm_scores = [0.91, 0.68, 0.47]

x = np.arange(len(models))
width = 0.34

fig, ax = plt.subplots(figsize=(8.2, 5.0), dpi=300)
bars1 = ax.bar(x - width/2, ptm_scores, width, label='pTM (Overall Fold)', color='#4A6FA5')
bars2 = ax.bar(x + width/2, iptm_scores, width, label='ipTM (Interface)', color='#6BA368')

ax.axhline(0.75, color='#C44E52', linestyle='--', linewidth=1.3, label='Target Threshold (ipTM = 0.75)')

for bars in (bars1, bars2):
    for bar in bars:
        h = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2, h + 0.018, f'{h:.2f}',
                ha='center', va='bottom', fontsize=10, fontweight='bold')

ax.set_title('AlphaFold3 Structure Prediction Metrics Comparison (BRD4-BD1)', fontsize=12.5, fontweight='bold', pad=14)
ax.set_ylabel('Confidence Score (0–1)', fontsize=11, fontweight='bold')
ax.set_xticks(x)
ax.set_xticklabels(models, fontsize=10)
ax.set_ylim(0, 1.12)
ax.yaxis.grid(True, linestyle=':', alpha=0.6)
ax.set_axisbelow(True)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
ax.legend(loc='upper right', fontsize=9.5)

plt.tight_layout()
plt.savefig('af3_metrics_comparison.png', dpi=300, bbox_inches='tight')
plt.show()