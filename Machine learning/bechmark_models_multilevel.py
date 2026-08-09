# %%

import numpy as np
import joblib
from sklearn.model_selection import StratifiedKFold, RandomizedSearchCV, cross_validate
from sklearn.ensemble import RandomForestClassifier, ExtraTreesClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.svm import LinearSVC
from scipy.stats import randint, uniform
from scipy.stats import ttest_rel
import xgboost as xgb
import lightgbm as lgb
import os

import pandas as pd
from sklearn.preprocessing import LabelEncoder
import matplotlib.pyplot as plt
import seaborn as sns


# %%
# CONFIG
N_SPLITS = 3
N_ITER = 100  # Number of iterations for RandomizedSearchCV
RANDOM_SEED = 1998
metrics = ['accuracy', 'f1', 'roc_auc']

# Phylogenetic levels to process
PHYLOGENETIC_LEVELS = ['Phylum', 'Class', 'Order', 'Family', 'genus']

skf = StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=RANDOM_SEED)

# PARAMETER SPACES
param_spaces = {
    'RandomForest': {
        'n_estimators': randint(100, 500),
        'max_depth': randint(3, 20),
        'min_samples_split': randint(2, 20),
        'min_samples_leaf': randint(1, 10),
        'max_features': ['sqrt', 'log2', None]
    },
    'ExtraTrees': {  
        'n_estimators': randint(100, 500),
        'max_depth': randint(3, 20),
        'min_samples_split': randint(2, 20),
        'min_samples_leaf': randint(1, 10),
        'max_features': ['sqrt', 'log2', None]
    },
    'XGBoost': {
        'n_estimators': randint(30, 500),
        'max_depth': randint(3, 15),
        'learning_rate': uniform(0.01, 0.3),
        'subsample': uniform(0.5, 0.5),
        'colsample_bytree': uniform(0.5, 0.5)
    },
    'LightGBM': {
        'n_estimators': randint(30, 500),
        'max_depth': randint(3, 15),
        'learning_rate': uniform(0.01, 0.3),
        'subsample': uniform(0.5, 0.5),
        'colsample_bytree': uniform(0.5, 0.5)
    },
    'LogisticRegression': {
        'C': uniform(0.01, 10)  # inverse regularization strength
    },
    'LinearSVC': {
        'C': uniform(0.01, 10)
    }
}

# %%

# MODEL DEFINITIONS
def get_model_defs():
    return {
        'RandomForest': RandomForestClassifier(random_state=RANDOM_SEED),
        'ExtraTrees': ExtraTreesClassifier(random_state=RANDOM_SEED),
        'XGBoost': xgb.XGBClassifier(eval_metric='error', random_state=RANDOM_SEED),
        'LightGBM': lgb.LGBMClassifier(random_state=RANDOM_SEED, feature_pre_filter=False, min_data_in_bin=1),
        'LogisticRegression': LogisticRegression(penalty='l1', solver='liblinear', random_state=RANDOM_SEED),
        'LinearSVC': LinearSVC(random_state=RANDOM_SEED, max_iter=5000)
    }

# %%
# MAIN LOOP THROUGH PHYLOGENETIC LEVELS

all_results = {}  # Store results for all levels

for level in PHYLOGENETIC_LEVELS:
    print(f"\n{'='*60}")
    print(f"Processing phylogenetic level: {level}")
    print(f"{'='*60}\n")
    
    # Load data frame and transform response variable
    X = pd.read_csv(f"data/predictors_meta_SC_rhizo_{level}.tsv", sep=" ")
    y = pd.read_csv(f"data/response_meta_SC_rhizo_{level}.tsv", sep=" ", header=0).values.ravel()
    
    le = LabelEncoder()
    y_encoded = le.fit_transform(y)  # transform data to 1/0
    
    # Create models folder for this level
    models_dir = f"models/{level}"
    os.makedirs(models_dir, exist_ok=True)
    
    # RUN TUNING + CV
    results = {}
    best_params = {}
    
    model_defs = get_model_defs()
    
    for name, model in model_defs.items():
        print(f"\n Tuning {name} for {level}...")
        
        search = RandomizedSearchCV(
            model, param_spaces[name], n_iter=N_ITER, scoring='accuracy',
            cv=skf, random_state=RANDOM_SEED, n_jobs=-1
        )
        search.fit(X, y_encoded)
        best_model = search.best_estimator_
        best_params[name] = search.best_params_
        
        print(f"Best params for {name}: {search.best_params_}")
        
        # Final CV with tuned model
        cv_results = cross_validate(best_model, X, y_encoded, cv=skf, scoring=metrics)
        results[name] = {m: cv_results[f'test_{m}'] for m in metrics}
        
        # RETRAIN BEST MODEL ON FULL DATA
        best_model.fit(X, y_encoded)
        save_path = f"{models_dir}/best_{name.replace(' ', '_').lower()}.pkl"
        joblib.dump(best_model, save_path)
        print(f"Saved {name} model to {save_path}")
    
    # CREATE LEADERBOARD FOR THIS LEVEL
    leaderboard_data = []
    for model_name, scores in results.items():
        row = {'Model': model_name}
        for metric, values in scores.items():
            row[f"{metric}_mean"] = values.mean()
            row[f"{metric}_std"] = values.std()
        leaderboard_data.append(row)
    
    leaderboard_df = pd.DataFrame(leaderboard_data)
    
    # Save leaderboard for this level
    leaderboard_path = f"{models_dir}/model_leaderboard_{level}.csv"
    leaderboard_df.to_csv(leaderboard_path, index=False)
    print(f"\n Leaderboard saved as {leaderboard_path}")
    
    print(f"\n Model Performance for {level} (mean ± std):")
    print(leaderboard_df)
    
    # Store results for master leaderboard
    all_results[level] = leaderboard_df

# %%
# CREATE MASTER LEADERBOARD COMBINING ALL LEVELS
print(f"\n{'='*60}")
print("Creating Master Leaderboard")
print(f"{'='*60}\n")

master_leaderboard_data = []
for level, leaderboard_df in all_results.items():
    for _, row in leaderboard_df.iterrows():
        master_row = {'Level': level}
        master_row.update(row.to_dict())
        master_leaderboard_data.append(master_row)

master_leaderboard_df = pd.DataFrame(master_leaderboard_data)
master_leaderboard_df.to_csv("models/master_leaderboard.csv", index=False)

print("\n Master Leaderboard (all phylogenetic levels):")
print(master_leaderboard_df)
print(f"\nMaster leaderboard saved to models/master_leaderboard.csv")

# %%
# CREATE PUBLICATION-READY BARPLOTS

# Set style for scientific publication
sns.set_style("whitegrid")

# Prepare data for plotting
plot_data = master_leaderboard_df.copy()

# Get unique levels and models
levels = plot_data['Level'].unique()
models = plot_data['Model'].unique()
n_levels = len(levels)
n_models = len(models)


# Define colors for models
colors = sns.color_palette("Set2", n_models)
model_colors = {model: colors[i] for i, model in enumerate(models)}

# ========== ACCURACY PLOT ==========
fig, ax = plt.subplots(figsize=(14, 8), dpi=300)

# Set bar width and positions
bar_width = 0.12
x_positions = np.arange(n_levels)

# Plot bars for each model
for idx, model in enumerate(models):
    model_data = plot_data[plot_data['Model'] == model]
    # Reorder to match levels
    model_data = model_data.set_index('Level').loc[levels].reset_index()
    
    x_pos = x_positions + (idx - n_models/2 + 0.5) * bar_width
    ax.bar(x_pos, model_data['accuracy_mean'], bar_width, 
           label=model, color=model_colors[model], 
           yerr=model_data['accuracy_std'], capsize=4, error_kw={'linewidth': 1.5})

# Customize plot for publication
ax.set_xlabel('Phylogenetic Level', fontsize=14, fontweight='bold')
ax.set_ylabel('Classification Accuracy (mean ± SD)', fontsize=14, fontweight='bold')
ax.set_title('Model Performance Across Phylogenetic Levels - Accuracy', fontsize=16, fontweight='bold', pad=20)

# Set x-axis ticks and labels
ax.set_xticks(x_positions)
ax.set_xticklabels(levels, fontsize=11)

# Improve legend
ax.legend(title='Model', title_fontsize=12, fontsize=11, 
          loc='lower right', frameon=True, shadow=True, ncol=2)

# Set y-axis limits to start from 0 and add some padding
ax.set_ylim(0, min(1.0, plot_data['accuracy_mean'].max() * 1.15))

# Improve grid
ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5, axis='y')
ax.set_axisbelow(True)

# Adjust tick label sizes
ax.tick_params(axis='both', labelsize=11)

# Tight layout to prevent label cutoff
plt.tight_layout()

# Save figure in multiple formats
fig.savefig('models/model_comparison_accuracy_barplot.png', dpi=300, bbox_inches='tight')
fig.savefig('models/model_comparison_accuracy_barplot.pdf', dpi=300, bbox_inches='tight')

print("\n Publication-ready accuracy barplot saved to:")
print("  - models/model_comparison_accuracy_barplot.png")
print("  - models/model_comparison_accuracy_barplot.pdf")

plt.close()

# ========== AUC PLOT ==========
fig, ax = plt.subplots(figsize=(14, 8), dpi=300)

# Plot bars for each model
for idx, model in enumerate(models):
    model_data = plot_data[plot_data['Model'] == model]
    # Reorder to match levels
    model_data = model_data.set_index('Level').loc[levels].reset_index()
    
    x_pos = x_positions + (idx - n_models/2 + 0.5) * bar_width
    ax.bar(x_pos, model_data['roc_auc_mean'], bar_width, 
           label=model, color=model_colors[model], 
           yerr=model_data['roc_auc_std'], capsize=4, error_kw={'linewidth': 1.5})

# Customize plot for publication
ax.set_xlabel('Phylogenetic Level', fontsize=14, fontweight='bold')
ax.set_ylabel('ROC AUC (mean ± SD)', fontsize=14, fontweight='bold')
ax.set_title('Model Performance Across Phylogenetic Levels - ROC AUC', fontsize=16, fontweight='bold', pad=20)

# Set x-axis ticks and labels
ax.set_xticks(x_positions)
ax.set_xticklabels(levels, fontsize=11)

# Improve legend
ax.legend(title='Model', title_fontsize=12, fontsize=11, 
          loc='lower right', frameon=True, shadow=True, ncol=2)

# Set y-axis limits to start from 0 and add some padding
ax.set_ylim(0, min(1.0, plot_data['roc_auc_mean'].max() * 1.15))

# Improve grid
ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5, axis='y')
ax.set_axisbelow(True)

# Adjust tick label sizes
ax.tick_params(axis='both', labelsize=11)

# Tight layout to prevent label cutoff
plt.tight_layout()

# Save figure in multiple formats
fig.savefig('models/model_comparison_auc_barplot.png', dpi=300, bbox_inches='tight')
fig.savefig('models/model_comparison_auc_barplot.pdf', dpi=300, bbox_inches='tight')

print("\n Publication-ready AUC barplot saved to:")
print("  - models/model_comparison_auc_barplot.png")
print("  - models/model_comparison_auc_barplot.pdf")

plt.close()
# %%
