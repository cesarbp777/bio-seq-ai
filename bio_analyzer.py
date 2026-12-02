class AnalizadorGenetico:
    def __init__(self, secuencia_adn):
        self.adn = secuencia_adn.upper().strip()
        self.tabla_codones = {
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
        # Masa molecular promedio en Daltons (Da) por aminoácido
        self.masas_aa = {
            'A': 89.1, 'R': 174.2, 'N': 132.1, 'D': 133.1, 'C': 121.2,
            'E': 147.1, 'Q': 146.2, 'G': 75.1, 'H': 155.2, 'I': 131.2,
            'L': 131.2, 'K': 146.2, 'M': 149.2, 'F': 165.2, 'P': 115.1,
            'S': 105.1, 'T': 119.1, 'W': 204.2, 'Y': 181.2, 'V': 117.1
        }

    def validar_secuencia(self):
        return all(base in "ATCG" for base in self.adn) and len(self.adn) >= 3

    def contenido_gc(self):
        """Calcula el porcentaje de Guanina-Citosina (estabilidad térmica del ADN)."""
        gc = self.adn.count('G') + self.adn.count('C')
        return (gc / len(self.adn)) * 100

    def transcribir_arn(self):
        """Dogma Central: Convierte ADN -> ARN mensajero (T -> U)."""
        return self.adn.replace('T', 'U')

    def traducir_proteina(self):
        """Ribosoma virtual: Lee tripletes (codones) y sintetiza la cadena polipeptídica."""
        arn = self.transcribir_arn()
        proteina = []
        for i in range(0, len(arn) - 2, 3):
            codon = arn[i:i+3]
            aa = self.tabla_codones.get(codon, '?')
            if aa == '*':  # Codón de parada (STOP)
                break
            proteina.append(aa)
        return "".join(proteina)

    def masa_molecular_proteina(self, proteina):
        if not proteina:
            return 0.0
        # Resta 18.015 Da por cada enlace peptídico (pérdida de molécula de agua H2O)
        masa_bruta = sum(self.masas_aa.get(aa, 0) for aa in proteina)
        agua_perdida = 18.015 * (len(proteina) - 1)
        return masa_bruta - agua_perdida

# --- INTERFAZ EN CONSOLA ---
print("╔════════════════════════════════════════════════════════╗")
print("║   🧬 BIO-SEQ AI: SIMULADOR MOLECULAR Y GENÉTICO v1.0   ║")
print("╚════════════════════════════════════════════════════════╝")
print("Ejemplo de secuencia (Fragmento Insulina): ATGGCCCTGTGGATGCGCCTCCTGCCCCTG")

seq = input("\nIngresa secuencia de ADN (bases A, T, C, G): ")
bio = AnalizadorGenetico(seq)

if bio.validar_secuencia():
    arn = bio.transcribir_arn()
    proteina = bio.traducir_proteina()
    gc = bio.contenido_gc()
    masa = bio.masa_molecular_proteina(proteina)

    print("\n🔬 --- ANÁLISIS BIOQUÍMICO ---")
    print(f"   • ARN Mensajero (ARNm):  {arn}")
    print(f"   • Proteína Sintetizada:  {proteina if proteina else 'Sin cadena válida'}")
    print(f"   • Estabilidad (GC %):    {gc:.1f}% (Enlaces triples de hidrógeno)")
    print(f"   • Masa Molecular:        {masa:.2f} Daltons (Da)")
else:
    print("❌ Error: Secuencia inválida. Usa solo nucleótidos A, T, C y G.")
