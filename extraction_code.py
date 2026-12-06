
from pathlib import Path

# Dossier racine du projet
DOSSIER_PROJET = Path(__file__).resolve().parent

# Nom du fichier texte qui contiendra tous les codes
FICHIER_SORTIE = DOSSIER_PROJET / "tous_les_codes.txt"


def recuperer_codes_python():
    with open(FICHIER_SORTIE, "w", encoding="utf-8") as fichier_sortie:

        # Parcourt tous les dossiers et sous-dossiers du projet
        for fichier_py in sorted(DOSSIER_PROJET.rglob("*.py")):

            # Évite de recopier le fichier de sortie si jamais il était en .py
            if fichier_py == Path(__file__).resolve():
                continue

            # Ignore les dossiers d'environnement virtuel et de cache
            if any(
                dossier in {".venv", "venv", "__pycache__", ".git"}
                for dossier in fichier_py.parts
            ):
                continue

            # Écrit le nom du fichier pour identifier le code
            chemin_relatif = fichier_py.relative_to(DOSSIER_PROJET)

            fichier_sortie.write("\n")
            fichier_sortie.write("=" * 80 + "\n")
            fichier_sortie.write(f"FICHIER : {chemin_relatif}\n")
            fichier_sortie.write("=" * 80 + "\n\n")

            # Récupère et écrit le contenu du fichier Python
            try:
                contenu = fichier_py.read_text(encoding="utf-8")
                fichier_sortie.write(contenu)
                fichier_sortie.write("\n")
            except (OSError, UnicodeDecodeError) as erreur:
                fichier_sortie.write(
                    f"[Impossible de lire ce fichier : {erreur}]\n"
                )

    print(f"Extraction terminée !")
    print(f"Fichier créé : {FICHIER_SORTIE}")


if __name__ == "__main__":
    recuperer_codes_python()
