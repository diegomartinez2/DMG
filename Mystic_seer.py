#!/usr/bin/env python
# -*- coding: utf-8 -*-
import random


class MysticSeer:
    """Simula la máquina adivinatoria de 'Nick of Time' (The Twilight Zone, S02E07)."""

    TRUTH_CARDS = [
        "IT HAS BEEN DECIDED IN YOUR FAVOR.",
        "THE OUTLOOK IS FAVORABLE; PROCEED WITH CAUTION.",
        "THE SIGNS POINT TOWARD AN UNEXPECTED TURN.",
        "DOUBT NOT WHAT IS ALREADY IN MOTION.",
    ]

    AMBIGUOUS_CARDS = [
        "THE ANSWER LIES BEYOND THE PRESENT MOMENT.",
        "ALL THINGS REMAIN POSSIBLE UNTIL CHOSEN.",
        "YOUR OWN RESOLVE WILL SHAPE THE OUTCOME.",
        "THE FUTURE KEEPS ITS OWN COUNSEL.",
    ]

    DREAD_CARDS = [
        "THE PATH AHEAD IS NARROW AND UNCERTAIN.",
        "NO ESCAPE IS VISIBLE FROM THIS POINT.",
        "A SHADOW FOLLOWS EVERY STEP YOU DELAY.",
        "THE CLOCK MOVES AGAINST THE INDECISIVE.",
    ]

    def __init__(self, real_truth_probability: float = 0.25, seed: int | None = None) -> None:
        self.real_truth_probability = real_truth_probability
        self.rng = random.Random(seed)
        self.pennies_inserted = 0
        self.questions_asked = 0
        self.obsession_level = 0.0  # Escala de 0.0 a 1.0

    def insert_penny_and_ask(self, question: str, factual_outcome: bool | None = None) -> dict:
        self.pennies_inserted += 1
        self.questions_asked += 1
        self.obsession_level = min(1.0, self.obsession_level + 0.14)

        is_true_prediction = self.rng.random() < self.real_truth_probability

        if factual_outcome is True and is_true_prediction:
            card = self.rng.choice(self.TRUTH_CARDS)
            mode = "ORÁCULO (acierto real o sugestión confirmada)"
        elif factual_outcome is False and is_true_prediction:
            card = self.rng.choice(self.DREAD_CARDS)
            mode = "ORÁCULO (advertencia adversa)"
        else:
            if self.obsession_level > 0.55 and self.rng.random() < 0.65:
                card = self.rng.choice(self.DREAD_CARDS)
                mode = "TRAMPA DE SUPERSTICIÓN (amplifica el miedo)"
            else:
                card = self.rng.choice(self.AMBIGUOUS_CARDS)
                mode = "AMBIGÜEDAD (el lector proyecta su propio sentido)"

        return {
            "turn": self.questions_asked,
            "pennies": self.pennies_inserted,
            "question": question,
            "card": card,
            "mode": mode,
            "obsession": round(self.obsession_level, 2),
        }


def run_interactive_or_demo(interactive: bool = False) -> None:
    seer = MysticSeer(real_truth_probability=0.35, seed=42)

    if interactive:
        print("Mystic Seer (1 centavo por pregunta). Escribe 'salir' para dejar la mesa.\n")
        while True:
            q = input("Tu pregunta: ").strip()
            if not q or q.lower() in {"salir", "exit", "quit"}:
                break
            res = seer.insert_penny_and_ask(q, factual_outcome=None)
            print(f"  [Centavo #{res['pennies']} | Obsesión: {res['obsession']:.2f}] -> {res['card']}")
            print(f"  ({res['mode']})\n")
    else:
        scenario = [
            ("¿Voy a conseguir el ascenso en la oficina?", True),
            ("¿El coche estará listo para seguir viaje a Nueva York?", None),
            ("¿Deberíamos quedarnos aquí hasta tener más respuestas?", None),
            ("¿Nos ocurrirá algo malo si salimos de Ridgeview ahora?", False),
            ("¿Hay alguna salida segura de este lugar?", False),
        ]
        for q, outcome in scenario:
            res = seer.insert_penny_and_ask(q, factual_outcome=outcome)
            print(f"[{res['turn']}] Centavos: {res['pennies']} | Obsesión: {res['obsession']:.2f}")
            print(f"    Pregunta: {res['question']}")
            print(f"    Tarjeta : {res['card']}")
            print(f"    Lectura : {res['mode']}\n")

    print("Diagnóstico final:")
    if seer.obsession_level >= 0.7:
        print("  -> Riesgo alto: atrapado en la 'tiranía del miedo y la superstición'.")
    else:
        print("  -> Margen intacto: la decisión sigue en manos de quien mira la tarjeta.")


if __name__ == "__main__":
    run_interactive_or_demo(interactive=False)
