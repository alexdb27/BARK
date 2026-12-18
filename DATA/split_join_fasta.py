#!/usr/bin/env python3

import argparse
import hashlib
from pathlib import Path

BUFFER_SIZE = 8 * 1024 * 1024


def sha256_file(path):
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        while True:
            data = handle.read(BUFFER_SIZE)
            if not data:
                break
            digest.update(data)

    return digest.hexdigest()


def split_file(source):
    source = Path(source)

    if not source.is_file():
        raise FileNotFoundError(f"Fichier introuvable : {source}")

    parts = [
        Path(f"{source}_part1"),
        Path(f"{source}_part2"),
        Path(f"{source}_part3"),
    ]

    existing = [str(path) for path in parts if path.exists()]
    if existing:
        raise FileExistsError(
            "Ces fichiers existent déjà et ne seront pas écrasés : "
            + ", ".join(existing)
        )

    total_size = source.stat().st_size
    base_size, remainder = divmod(total_size, 3)

    print(f"Fichier source : {source}")
    print(f"Taille : {total_size:,} octets")
    print(f"SHA-256 : {sha256_file(source)}")

    with source.open("rb") as input_handle:
        for index, part_path in enumerate(parts):
            part_size = base_size + (1 if index < remainder else 0)
            remaining = part_size

            with part_path.open("xb") as output_handle:
                while remaining > 0:
                    data = input_handle.read(min(BUFFER_SIZE, remaining))
                    if not data:
                        raise EOFError(
                            "Fin de fichier inattendue pendant la découpe."
                        )
                    output_handle.write(data)
                    remaining -= len(data)

            print(f"Créé : {part_path} ({part_size:,} octets)")

    print("\nDécoupe terminée. Le fichier original a été conservé.")


def join_files(source_name, output_name):
    parts = [
        Path(f"{source_name}_part1"),
        Path(f"{source_name}_part2"),
        Path(f"{source_name}_part3"),
    ]

    missing = [str(path) for path in parts if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            "Parties manquantes : " + ", ".join(missing)
        )

    output = Path(output_name)

    if output.exists():
        raise FileExistsError(
            f"Le fichier de sortie existe déjà : {output}\n"
            "Choisissez un autre chemin pour éviter de l'écraser."
        )

    if not output.parent.is_dir():
        raise FileNotFoundError(
            f"Le dossier de sortie n'existe pas : {output.parent}"
        )

    with output.open("xb") as output_handle:
        for part_path in parts:
            print(f"Lecture : {part_path}")

            with part_path.open("rb") as input_handle:
                while True:
                    data = input_handle.read(BUFFER_SIZE)
                    if not data:
                        break
                    output_handle.write(data)

    print(f"\nFichier reconstitué : {output}")
    print(f"Taille : {output.stat().st_size:,} octets")
    print(f"SHA-256 : {sha256_file(output)}")


def main():
    parser = argparse.ArgumentParser(
        description="Découper un fichier en 3 parties ou le reconstituer."
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    split_parser = subparsers.add_parser(
        "split", help="Découper le fichier en trois parties"
    )
    split_parser.add_argument("fichier", help="Fichier source")

    join_parser = subparsers.add_parser(
        "join", help="Reconstituer le fichier à partir des trois parties"
    )
    join_parser.add_argument(
        "nom_original",
        help="Nom ou chemin commun avant les suffixes _part1, _part2 et _part3",
    )
    join_parser.add_argument(
        "sortie",
        help="Chemin du fichier reconstitué, qui ne doit pas déjà exister",
    )

    args = parser.parse_args()

    try:
        if args.command == "split":
            split_file(args.fichier)
        elif args.command == "join":
            join_files(args.nom_original, args.sortie)
    except (OSError, EOFError) as error:
        parser.exit(status=1, message=f"Erreur : {error}\n")


if __name__ == "__main__":
    main()
