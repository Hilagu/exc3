"""
סקריפט ליצירת ויזואליזציות של נתוני הגנים
מצריך: pandas, matplotlib, seaborn
התקנה: pip install pandas matplotlib seaborn
"""

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
from collections import Counter

# הגדרת עברית
plt.rcParams['font.family'] = 'Arial Unicode MS'  # או 'DejaVu Sans' אם אין תמיכה בעברית
plt.rcParams['axes.unicode_minus'] = False

# יצירת תיקיית תוצאות
os.makedirs('charts', exist_ok=True)

# קריאת הנתונים
print("קורא קבצי נתונים...")
train_df = pd.read_csv('../train.csv')
test_df = pd.read_csv('../test.csv')
val_df = pd.read_csv('../validation.csv')

# איחוד כל הנתונים
all_df = pd.concat([train_df, test_df, val_df], ignore_index=True)

print(f"סה\"כ רשומות: {len(all_df)}")

# 1. גרף עוגה - חלוקת GeneType
print("יוצר גרף עוגה - GeneType...")
gene_type_counts = all_df['GeneType'].value_counts()
colors = sns.color_palette("Set3", len(gene_type_counts))

plt.figure(figsize=(12, 8))
plt.pie(gene_type_counts.values, labels=gene_type_counts.index, autopct='%1.1f%%', 
        colors=colors, startangle=90)
plt.title('חלוקת סוגי גנים (GeneType)', fontsize=16, fontweight='bold')
plt.tight_layout()
plt.savefig('charts/gene_type_pie.png', dpi=300, bbox_inches='tight')
plt.close()

# 2. גרף עמודות - GeneType
print("יוצר גרף עמודות - GeneType...")
plt.figure(figsize=(14, 8))
gene_type_counts_sorted = gene_type_counts.sort_values(ascending=False)
bars = plt.bar(range(len(gene_type_counts_sorted)), gene_type_counts_sorted.values, 
               color=colors[:len(gene_type_counts_sorted)])
plt.xlabel('סוג גן', fontsize=12)
plt.ylabel('מספר רשומות', fontsize=12)
plt.title('התפלגות סוגי גנים', fontsize=16, fontweight='bold')
plt.xticks(range(len(gene_type_counts_sorted)), gene_type_counts_sorted.index, 
           rotation=45, ha='right')
plt.grid(axis='y', alpha=0.3)

# הוספת מספרים על העמודות
for i, bar in enumerate(bars):
    height = bar.get_height()
    plt.text(bar.get_x() + bar.get_width()/2., height,
             f'{int(height)}',
             ha='center', va='bottom', fontsize=9)

plt.tight_layout()
plt.savefig('charts/gene_type_bar.png', dpi=300, bbox_inches='tight')
plt.close()

# 3. חלוקה בין קבצים
print("יוצר גרף חלוקה בין קבצים...")
file_counts = {
    'Train': len(train_df),
    'Test': len(test_df),
    'Validation': len(val_df)
}

plt.figure(figsize=(10, 6))
bars = plt.bar(file_counts.keys(), file_counts.values(), 
               color=['#3498db', '#e74c3c', '#2ecc71'])
plt.ylabel('מספר רשומות', fontsize=12)
plt.title('חלוקת נתונים בין קבצים', fontsize=16, fontweight='bold')
plt.grid(axis='y', alpha=0.3)

for bar in bars:
    height = bar.get_height()
    plt.text(bar.get_x() + bar.get_width()/2., height,
             f'{int(height)}',
             ha='center', va='bottom', fontsize=11, fontweight='bold')

plt.tight_layout()
plt.savefig('charts/file_distribution.png', dpi=300, bbox_inches='tight')
plt.close()

# 4. חלוקת GeneType לפי קובץ
print("יוצר גרף חלוקת GeneType לפי קובץ...")
train_types = train_df['GeneType'].value_counts()
test_types = test_df['GeneType'].value_counts()
val_types = val_df['GeneType'].value_counts()

all_types = sorted(set(train_types.index) | set(test_types.index) | set(val_types.index))

fig, ax = plt.subplots(figsize=(16, 8))
x = range(len(all_types))
width = 0.25

train_values = [train_types.get(t, 0) for t in all_types]
test_values = [test_types.get(t, 0) for t in all_types]
val_values = [val_types.get(t, 0) for t in all_types]

ax.bar([i - width for i in x], train_values, width, label='Train', color='#3498db')
ax.bar(x, test_values, width, label='Test', color='#e74c3c')
ax.bar([i + width for i in x], val_values, width, label='Validation', color='#2ecc71')

ax.set_xlabel('סוג גן', fontsize=12)
ax.set_ylabel('מספר רשומות', fontsize=12)
ax.set_title('חלוקת סוגי גנים לפי קובץ', fontsize=16, fontweight='bold')
ax.set_xticks(x)
ax.set_xticklabels(all_types, rotation=45, ha='right')
ax.legend()
ax.grid(axis='y', alpha=0.3)

plt.tight_layout()
plt.savefig('charts/gene_type_by_file.png', dpi=300, bbox_inches='tight')
plt.close()

# 5. אורך רצפים (אם יש)
print("יוצר גרף אורך רצפים...")
all_df['SequenceLength'] = all_df['NucleotideSequence'].str.len()
sequence_lengths = all_df['SequenceLength']

plt.figure(figsize=(12, 6))
plt.hist(sequence_lengths, bins=50, color='#9b59b6', edgecolor='black', alpha=0.7)
plt.xlabel('אורך רצף (מספר נוקלאוטידים)', fontsize=12)
plt.ylabel('תדירות', fontsize=12)
plt.title('התפלגות אורכי רצפי נוקלאוטידים', fontsize=16, fontweight='bold')
plt.grid(axis='y', alpha=0.3)
plt.axvline(sequence_lengths.mean(), color='red', linestyle='--', 
            label=f'ממוצע: {sequence_lengths.mean():.0f}')
plt.legend()
plt.tight_layout()
plt.savefig('charts/sequence_length_distribution.png', dpi=300, bbox_inches='tight')
plt.close()

# 6. אורך רצפים לפי GeneType
print("יוצר גרף אורך רצפים לפי GeneType...")
top_types = gene_type_counts.head(5).index
df_top_types = all_df[all_df['GeneType'].isin(top_types)]

plt.figure(figsize=(14, 8))
sns.boxplot(data=df_top_types, x='GeneType', y='SequenceLength', palette='Set2')
plt.xlabel('סוג גן', fontsize=12)
plt.ylabel('אורך רצף', fontsize=12)
plt.title('התפלגות אורכי רצפים לפי סוג גן (5 המובילים)', fontsize=16, fontweight='bold')
plt.xticks(rotation=45, ha='right')
plt.grid(axis='y', alpha=0.3)
plt.tight_layout()
plt.savefig('charts/sequence_length_by_gene_type.png', dpi=300, bbox_inches='tight')
plt.close()

# 7. טבלת סיכום סטטיסטיקות
print("יוצר טבלת סיכום...")
summary_stats = {
    'Metric': [
        'סה"כ רשומות',
        'מספר סוגי גנים ייחודיים',
        'אורך רצף ממוצע',
        'אורך רצף מינימלי',
        'אורך רצף מקסימלי',
        'מספר גנים ייחודיים (Symbol)',
        'מספר GeneGroupMethod ייחודיים'
    ],
    'Value': [
        len(all_df),
        all_df['GeneType'].nunique(),
        f"{sequence_lengths.mean():.2f}",
        sequence_lengths.min(),
        sequence_lengths.max(),
        all_df['Symbol'].nunique(),
        all_df['GeneGroupMethod'].nunique()
    ]
}

summary_df = pd.DataFrame(summary_stats)
summary_df.to_csv('charts/summary_statistics.csv', index=False, encoding='utf-8-sig')

print("\n" + "="*50)
print("סיכום:")
print("="*50)
print(summary_df.to_string(index=False))
print("\nכל הגרפים נשמרו בתיקיית charts/")

