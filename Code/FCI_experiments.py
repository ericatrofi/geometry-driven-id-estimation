import numpy as np
import sys
sys.path.insert(0, '/Users/erica/Library/CloudStorage/OneDrive-USI/RESEARCH FOLDER/THESIS/pyFCI')

from pyFCI import center_and_normalize, FCI, FCI_MC, fit_FCI, local_FCI

def generate_hypercube(d, N, D):
    """Generate N points uniformly in d-dimensional hypercube, embedded in D dimensions"""
    data = np.random.uniform(-1, 1, size=(N, d))
    # Embed in D dimensions by padding with zeros
    if D > d:
        padding = np.zeros((N, D - d))
        data = np.hstack([data, padding])
    return data


def generate_gaussian(d, N, D = None):
    """Generate N points from Gaussian in d dimensions, embedded in D dimensions"""
    data = np.random.normal(0, 1, size=(N, d))
    # if D is not None
    if D > d: 
        padding = np.zeros((N, D - d))
        data = np.hstack([data, padding])
    return data

# Grid parameters matching R code
ds = [4, 6, 8, 15, 30, 50, 100, 200]
Ns = [10, 50, 500, 1000]
D = 500
n_sim = 5
centers = 20
type_data = 'HyperCube' 

hcresults = []

for d in ds:
    for N in Ns:
        print(f"\nProcessing: d={d}, N={N}, D={D}")
        
        for sim in range(n_sim):
            # Generate hypercube data embedded in D dimensions
            hc_data = generate_hypercube(d, N, D)
            
            if type_data == 'HyperCube':
                    hc_data = generate_hypercube(d, N, D)
            else:  # Gaussian
                    hc_data = generate_gaussian(d, N, D) 
            # Global FCI (exact enumeration, no MC)
            print(f"  Computing global FCI...")
            normalized_data = center_and_normalize(hc_data)
            fci_curve = FCI(normalized_data)
            
            # Fit the FCI curve
            fit_result = fit_FCI(fci_curve)
            d_est_global, x0_fit, mse = fit_result
            
            print(f"    Global FCI: d_est={d_est_global:.2f}, x0={x0_fit:.4f}, mse={mse:.6f}")
            
            hcresults.append({
                'd_true': d,
                'N': N,
                'D': D,
                'type': type_data,
                'sim': sim,
                'method': 'global_FCI',
                'd_estimated': d_est_global,
                'x0': x0_fit,
                'mse': mse
            })

# Save results
import pandas as pd

results_df = pd.DataFrame(results)
hcresults_df = pd.DataFrame(hcresults)
# bind the two dataframes
results_df = pd.concat([results_df, hcresults_df], ignore_index=True)

results_df.to_csv('FCI_experiments_python.csv', index=False)
df = pd.read_csv('FCI_experiments_python.csv')
print(df)

summary = df.groupby(['type', 'd_true', 'N']).agg({
    'd_estimated': ['mean', 'std'],
    'mse': 'mean'
}).reset_index()
summary.columns = ['type', 'd_true', 'N', 'mean_d', 'std_d', 'mse']
print(summary)

import matplotlib.pyplot as plt
import seaborn as sns

# Plot 1: Side-by-side comparison for each dataset type
fig, axes = plt.subplots(1, 2, figsize=(14, 7), sharey=True)

for idx, dtype in enumerate(['HyperCube', 'Gaussian']):
    ax = axes[idx]
    subset = summary[summary['type'] == dtype]
    
    for d in subset['d_true'].unique():
        data_d = subset[subset['d_true'] == d].sort_values('N')
        ax.axhline(y=d, linestyle='--', color='black', alpha=0.2)
        ax.errorbar(data_d['N'], data_d['mean_d'], yerr=data_d['std_d'], 
                   marker='o', label=f'd={d}', capsize=5, linewidth=2)
    
    # Reference line where estimate = true d
    ax.set_yscale('log')
    ax.set_xscale('log')
    # limit the y-axis to a reasonable range
    ax.set_ylim([2, max(ds) + 250])
    ax.set_xticks(Ns)
    ax.set_xticklabels(Ns)
    ax.set_yticks(ds)
    ax.set_yticklabels(ds)
    ax.set_xlabel('N', fontsize=12)
    ax.set_ylabel('Estimated ID', fontsize=12)
    ax.set_title(f'{dtype}', fontsize=11)
    ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('FCI_results_comparison.png', dpi=300, bbox_inches='tight')
print("Saved: FCI_results_comparison.png")
plt.show()

# Plot 2: Overlaid comparison for same d values
fig, axes = plt.subplots(2, 2, figsize=(12, 10))
ds_to_plot = [4, 8, 50, 200]

for idx, d in enumerate(ds_to_plot):
    ax = axes[idx // 2, idx % 2]
    
    for dtype in ['HyperCube', 'Gaussian']:
        subset = summary[(summary['type'] == dtype) & (summary['d_true'] == d)].sort_values('N')
        ax.errorbar(subset['N'], subset['mean_d'], yerr=subset['std_d'],
                   marker='o', label=dtype, capsize=5, linewidth=2, markersize=8)
    
    ax.axhline(y=d, linestyle='--', color='black', alpha=0.5, label=f'True d={d}')
    ax.set_xscale('log')
    ax.set_xlabel('N (samples)', fontsize=11)
    ax.set_ylabel('ID', fontsize=11)
    ax.set_title(f'd = {d}', fontsize=12, fontweight='bold')
    ax.legend(loc='best', fontsize=10)
    ax.grid(True, alpha=0.3)
    ax.set_ylim([d - 2, d + 2])

plt.tight_layout()
plt.savefig('FCI_results_by_dimension.png', dpi=300, bbox_inches='tight')
print("Saved: FCI_results_by_dimension.png")
plt.show()

print("\n" + "="*60)
print("FINAL SUMMARY")
print("="*60)
print(summary.to_string(index=False))