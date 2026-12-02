import streamlit as st
import plotly.graph_objects as go

st.set_page_config(page_title="Bio-Seq AI", page_icon="🧬", layout="centered")

# Escala de Hidropatía de Kyte-Doolittle (Química de aminoácidos)
HIDROPATIA = {
    'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5, 'M': 1.9, 'A': 1.8,
    'G': -0.4, 'T': -0.7, 'S': -0.8, 'W': -0.9, 'Y': -1.3, 'P': -1.6,
    'H': -3.2, 'E': -3.5, 'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5
}

MASAS = {
    'A': 89.1, 'R': 174.2, 'N': 132.1, 'D': 133.1, 'C': 121.2,
    'E': 147.1, 'Q': 146.2, 'G': 75.1, 'H': 155.2, 'I': 131.2,
    'L': 131.2, 'K': 146.2, 'M': 149.2, 'F': 165.2, 'P': 115.1,
    'S': 105.1, 'T': 119.1, 'W': 204.2, 'Y': 181.2, 'V': 117.1
}

CODONES = {
    'AUG': 'M', 'UUU': 'F', 'UUC': 'F', 'UUA': 'L', 'UUG': 'L',
    'UCU': 'S', 'UCC': 'S', 'UCA': 'S', 'UCG': 'S', 'UAU': 'Y',
    'UAC': 'Y', 'UAA': '*', 'UAG': '*', 'UGU': 'C', 'UGC': 'C',
    'UGA': '*', 'UGG': 'W', 'CUU': 'L', 'CUC': 'L', 'CUA': 'L',
    'CUG': 'L', 'CCU': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'CAU': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q', 'CGU': 'R',
    'CGC': 'R', 'CGA': 'R', 'CGG': 'R', 'AUU': 'I', 'AUC': 'I',
    'AUA': 'I', 'ACU': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'AAU': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K', 'AGU': 'S',
    'AGC': 'S', 'AGA': 'R', 'AGG': 'R', 'GUU': 'V', 'GUC': 'V',
    'GUA': 'V', 'GUG': 'V', 'GCU': 'A', 'GCC': 'A', 'GCA': 'A',
    'GCG': 'A', 'GAU': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGU': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
}

st.title("🧬 Bio-Seq AI")
st.subheader("Simulador de Transcripción Genética y Química de Proteínas")

genes_ejemplo = {
    "Insulina Humana (Fragmento)": "ATGGCCCTGTGGATGCGCCTCCTGCCCCTGCTGGCGCTGCTGGCCCTCTGGGGACCTGACCCAGCCGCAGCC",
    "Hemoglobina Beta (Normal)": "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTT",
    "Hemoglobina (Mutación Falciforme)": "ATGGTGCATCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAGTT"
}

seleccion = st.selectbox("Selecciona un gen real o escribe el tuyo abajo:", list(genes_ejemplo.keys()))
adn = st.text_input("Secuencia de ADN (5' ➔ 3'):", value=genes_ejemplo[seleccion]).upper().strip()

if adn and all(b in "ATCG" for b in adn) and len(adn) >= 3:
    arn = adn.replace('T', 'U')
    proteina = []
    for i in range(0, len(arn) - 2, 3):
        aa = CODONES.get(arn[i:i+3], '?')
        if aa == '*': break
        proteina.append(aa)
    prot_str = "".join(proteina)

    gc = ((adn.count('G') + adn.count('C')) / len(adn)) * 100
    masa = sum(MASAS.get(a, 0) for a in prot_str) - (18.015 * max(0, len(prot_str) - 1))

    c1, c2, c3 = st.columns(3)
    c1.metric("Longitud ADN", f"{len(adn)} pb")
    c2.metric("Contenido GC", f"{gc:.1f}%")
    c3.metric("Masa Proteína", f"{masa:.1f} Da")

    st.write("**ARN Mensajero (ARNm):**")
    st.code(arn, language="text")
    st.write(f"**Cadena de Aminoácidos ({len(prot_str)} residuos):**")
    st.code("-".join(proteina), language="text")

    if len(proteina) > 1:
        st.divider()
        st.subheader("🧪 Perfil Químico de Hidropatía (Kyte-Doolittle)")
        st.caption("Valores positivos (+) = Hidrofóbico (interior de la proteína) | Negativos (-) = Hidrofílico (contacto con agua)")

        valores_hidro = [HIDROPATIA.get(aa, 0) for aa in proteina]
        etiquetas = [f"{i+1}:{aa}" for i, aa in enumerate(proteina)]

        fig = go.Figure(go.Scatter(
            x=etiquetas, y=valores_hidro, mode='lines+markers',
            line=dict(color='#00FFAA', width=3), marker=dict(size=8)
        ))
        fig.add_hline(y=0, line_dash="dash", line_color="rgba(255,255,255,0.4)")
        fig.update_layout(
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            font=dict(color="white"), yaxis_title="Índice Hidropático",
            margin=dict(l=20, r=20, t=20, b=20)
        )
        st.plotly_chart(fig, use_container_width=True)
else:
    st.error("⚠️ Ingresa una secuencia válida usando únicamente las bases A, T, C y G.")
