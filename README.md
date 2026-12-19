# amp-predictor
Biological AI assignment – antimicrobial peptide prediction prototype
# Antimicrobial Peptide (AMP) Predictor

A simple machine-learning prototype that predicts whether a short peptide (5-50 amino acids) is an **antimicrobial peptide** from its sequence alone.

Built as an MSc Biotechnology assignment (Semester I, Batch 2026-2028) by Ananya.

| | Link |
|---|---|
| **Code** (this repository) | https://github.com/pinkgrin/amp-predictor |
| **Run the notebook and demo in Colab** | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/pinkgrin/amp-predictor/blob/main/AMP_Predictor_Prototype.ipynb) |

## Working demo (input -> prediction)

The demo is a [Gradio](https://www.gradio.app/) web app that takes a peptide sequence and returns the probability that it is an antimicrobial peptide, together with its physicochemical descriptors.

**To run it:** click the "Open In Colab" badge, choose *Runtime -> Run all*, and wait for the last cell. It prints a public link of the form `https://xxxx.gradio.live`; open it and paste a sequence. The link is temporary and works only while the Colab session is running.

**Screenshots of the working demo**

| Antimicrobial peptide (magainin 2) | Non-AMP (insulin B-chain) | Invalid input |
|---|---|---|
| ![AMP prediction](screenshots/demo_amp.png) | ![Non-AMP prediction](screenshots/demo_non_amp.png) | ![Error message](screenshots/demo_error.png) |

Example inputs:

- `GIGKFLHSAKKFGKAFVGEIMNS` (magainin 2, a known AMP)
- `GIGAVLKVLTTGLPALISWIKRKRQQ` (melittin, a known AMP)
- `FVNQHLCGSHLVEALYLVCGERGFFYTPKT` (insulin B-chain, not an AMP)

## Problem and biological relevance

Antimicrobial resistance is making many antibiotics less effective. Antimicrobial peptides (AMPs) are short host-defence peptides, usually cationic and amphipathic, that kill microbes by disrupting their membranes (Zasloff, 2002; Brogden, 2005). Testing peptides in the laboratory is slow and expensive, so a sequence-based classifier can help prioritise which candidates to synthesise and test (Veltri et al., 2018).

**Task:** binary classification, peptide sequence -> AMP (1) or non-AMP (0), with a probability.

## Dataset

UniProtKB/Swiss-Prot, manually reviewed entries, length 5-50 aa, downloaded through the UniProt REST API (UniProt Consortium, 2023).

- **AMP:** keyword "Antimicrobial" (KW-0929)
- **Non-AMP:** no Antimicrobial, Antibiotic, Bacteriocin, Fungicide or Defensin keyword
- Raw: 1,156 AMPs and 12,081 non-AMPs. After cleaning and balancing: 1,047 per class (2,094 total); 1,675 training and 419 test sequences.

## Method

1. **Cleaning:** 20 standard amino acids only, conflicting and duplicate sequences removed, classes balanced by random under-sampling (seed 42).
2. **Feature encoding:** one-hot (1,000 features), 2-mer frequencies (400), 12 physicochemical descriptors, and a combined set (412).
3. **Algorithms:** logistic regression (baseline), random forest, gradient boosting, compared by 5-fold cross-validation (ROC-AUC) on the training set.
4. **Tuning:** randomised search (15 combinations) on the best model.
5. **Evaluation:** accuracy, precision, recall, F1 and ROC-AUC on a held-out 20% test set.

## Results

| Cross-validated ROC-AUC | Logistic regression | Random forest | Gradient boosting |
|---|---|---|---|
| One-hot | 0.845 | **0.937** | 0.920 |
| 2-mer | 0.814 | 0.914 | 0.904 |
| Descriptors | 0.784 | 0.921 | 0.914 |
| Combined | 0.822 | 0.932 | 0.925 |

Test-set performance of the tuned random forest with one-hot encoding:

| Accuracy | Precision | Recall | F1 | ROC-AUC |
|---|---|---|---|---|
| 87.4% | 90.2% | 83.7% | 86.8% | 0.945 |

A random forest trained on only the 12 descriptors reached a test ROC-AUC of 0.953. Net charge at pH 7.4 and molecular weight were the most important descriptors.

## Repository contents

| File | Purpose |
|---|---|
| `AMP_Predictor_Prototype.ipynb` | Full pipeline: data download, preprocessing, encoding, model comparison, tuning, evaluation, interpretation, demo |
| `features.py` | Sequence cleaning, feature encoders and the prediction helper (shared by the notebook and the app) |
| `app.py` | Gradio web application |
| `screenshots/` | Screenshots of the working demo |
| `amp_model.joblib` | Trained model |
| `requirements.txt` | Python dependencies |

## How to run

**In Colab (recommended):** click the "Open in Colab" badge above and run the cells from top to bottom. No data upload is needed.

**Locally:**

```bash
pip install -r requirements.txt
python app.py
```

Then open the local address that Gradio prints.

## Limitations

- Swiss-Prot non-AMPs are not experimentally confirmed to lack antimicrobial activity.
- Related peptides can appear in both training and test sets, which may inflate scores; clustering (for example with CD-HIT) before splitting would give a stricter estimate.
- The model may partly use peptide size as a shortcut.
- It predicts AMP-likeness only, not potency, toxicity or target organism, and has no experimental validation.

## References

- Brogden KA. (2005) Antimicrobial peptides: pore formers or metabolic inhibitors in bacteria? *Nat Rev Microbiol* 3:238-250.
- Cock PJA et al. (2009) Biopython. *Bioinformatics* 25:1422-1423.
- Pedregosa F et al. (2011) Scikit-learn: machine learning in Python. *J Mach Learn Res* 12:2825-2830.
- The UniProt Consortium. (2023) UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Res* 51:D523-D531.
- Veltri D, Kamath U, Shehu A. (2018) Deep learning improves antimicrobial peptide recognition. *Bioinformatics* 34:2740-2747.
- Zasloff M. (2002) Antimicrobial peptides of multicellular organisms. *Nature* 415:389-395.

*This is a student prototype for educational purposes. Predictions are not experimental evidence of antimicrobial activity.*

