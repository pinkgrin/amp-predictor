import gradio as gr
import joblib
import features

bundle = joblib.load("amp_model.joblib")

def predict(sequence):
    try:
        r = features.predict_peptide(sequence, bundle)
    except ValueError as e:
        raise gr.Error(str(e))
    p = r["probability_AMP"]
    desc = "\n".join(f"{k}: {v:.2f}" for k, v in r["descriptors"].items())
    return {"Antimicrobial": p, "Non-antimicrobial": 1 - p}, desc

demo = gr.Interface(
    fn=predict,
    inputs=gr.Textbox(label="Peptide sequence (5-50 amino acids, one-letter code)",
                      placeholder="e.g. GIGKFLHSAKKFGKAFVGEIMNS"),
    outputs=[gr.Label(label="Prediction"),
             gr.Textbox(label="Physicochemical descriptors", lines=12)],
    title="Antimicrobial Peptide (AMP) Predictor",
    description=("Machine-learning prototype trained on UniProt/Swiss-Prot peptides. "
                 "Predicts AMP-likeness from sequence only; it is not experimental proof of activity."),
    examples=[["GIGKFLHSAKKFGKAFVGEIMNS"], ["GIGAVLKVLTTGLPALISWIKRKRQQ"], ["FVNQHLCGSHLVEALYLVCGERGFFYTPKT"]],
)

if __name__ == "__main__":
    demo.launch()
