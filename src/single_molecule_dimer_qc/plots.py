from __future__ import annotations
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd


def plot_duration_histogram(durations: pd.DataFrame, output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8,5))
    if not durations.empty:
        ax.hist(durations['duration_s'] * 1000, bins=20)
    ax.set_xlabel('Colocalization duration (ms)')
    ax.set_ylabel('Events')
    ax.set_title('Single-molecule colocalization duration distribution')
    fig.tight_layout(); fig.savefig(output_path, dpi=180); plt.close(fig)


def plot_colocalization_index(summary: pd.DataFrame, output_path: Path) -> None:
    pivot = summary.pivot_table(index='receptor', columns='condition', values='mean_colocalization_index', aggfunc='mean')
    fig, ax = plt.subplots(figsize=(8,5))
    pivot.plot(kind='bar', ax=ax)
    ax.set_ylabel('Colocalization index')
    ax.set_title('PCCF-like colocalization index')
    fig.tight_layout(); fig.savefig(output_path, dpi=180); plt.close(fig)


def plot_kinetic_constants(summary: pd.DataFrame, output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8,5))
    for receptor, group in summary.groupby('receptor'):
        ax.plot(group['condition'], group['mean_koff_s_inv'], marker='o', label=receptor)
    ax.set_ylabel('koff estimate (s^-1)')
    ax.set_title('Estimated dissociation-rate summary')
    ax.legend()
    fig.tight_layout(); fig.savefig(output_path, dpi=180); plt.close(fig)


def plot_functional_integration(integrated: pd.DataFrame, output_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8,5))
    ax.scatter(integrated['mean_colocalization_index'], integrated['gprotein_response'], s=80, alpha=0.75)
    for _, row in integrated.iterrows():
        ax.annotate(f"{row['receptor']} {row['condition']}", (row['mean_colocalization_index'], row['gprotein_response']), xytext=(5,5), textcoords='offset points', fontsize=8)
    ax.set_xlabel('Mean colocalization index')
    ax.set_ylabel('G-protein response')
    ax.set_title('Dimerization proxy vs functional response')
    ax.grid(alpha=0.25)
    fig.tight_layout(); fig.savefig(output_path, dpi=180); plt.close(fig)
