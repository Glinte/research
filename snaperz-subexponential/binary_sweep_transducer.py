"""Four-state binary sweep and exponential power-transducer witnesses.

Words with z zeros encode z+1 occupancies, including the final unfinished
run. The finite map is a permutation. Dyck words encode a Catalan state
with an extra zero cell; its last gate is inert.
"""

from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep


TRANSITIONS = {
    "N": {"0": ("0", "N"), "1": ("", "T")},
    "T": {"0": ("1", "R"), "1": ("1", "S")},
    "S": {"0": ("0", "T"), "1": ("1", "S")},
    "R": {"0": ("00", "N"), "1": ("1", "R")},
}
FINAL = {"N": "", "T": "1", "S": "1", "R": "0"}
LAG = {"N": 0, "T": 1, "S": 1, "R": 1}
MASS = {"N": 0, "T": 1, "S": 1, "R": 0}


def encode_composition(state):
    return "0".join("1" * a for a in state)


def decode_composition(word):
    if set(word) - {"0", "1"}:
        raise ValueError("binary word required")
    return tuple(map(len, word.split("0")))


def encode_catalan(state):
    return encode_composition((*state, 0))


def feed(state, word):
    output = []
    for bit in word:
        emitted, state = TRANSITIONS[state][bit]
        output.append(emitted)
    return state, "".join(output)


def binary_sweep(word):
    state, output = feed("N", word)
    return output + FINAL[state]


def inverse_binary_sweep(word):
    # Independent reversible occupancy gates, not a searched inverse table.
    return encode_composition(inverse_sweep(decode_composition(word)))


def cascade_feed(configuration, word):
    after = []
    for state in configuration:
        state, word = feed(state, word)
        after.append(state)
    return tuple(after), word


def cascade_final(configuration):
    word = ""
    for state in configuration:
        state, output = feed(state, word)
        word = output + FINAL[state]
    return word


def binary_power(word, exponent):
    if type(exponent) is not int or exponent < 0:
        raise ValueError("nonnegative integer exponent required")
    after, output = cascade_feed(("N",) * exponent, word)
    return output + cascade_final(after)


def control_word(signature):
    """Reach any supplied S/R configuration with <=2k+1 input symbols.

    The constructor uses k inverse sweeps on O(k)-length compositions;
    it does not enumerate the 2^k configurations.
    """
    if set(signature) - {"S", "R"}:
        raise ValueError("an S/R signature is required")
    word = "1"
    for state in reversed(signature):
        word = inverse_binary_sweep(word + ("0" if state == "R" else "")) + "1"
    return word


def witness(signature, padding=0):
    signature = tuple(signature)
    k = len(signature)
    if k < 1 or type(padding) is not int or padding < 0:
        raise ValueError("nonempty signature and nonnegative padding required")
    control = control_word(signature)
    r = signature.count("R")
    prefix = "1" * (6*k) + "0" * (4*k-r) + control
    h = 3*k+1
    zero_suffix = "0" * h + "10" + "10" * padding
    one_suffix = "1" + "0" * (h+1) + "10" * padding
    return {"signature": "".join(signature), "power": k,
            "width": 7*k+2+padding, "control": control,
            "prefix": prefix, "zero_suffix": zero_suffix, "one_suffix": one_suffix}


def is_dyck(word):
    height = 0
    for bit in word:
        height += 1 if bit == "1" else -1
        if height < 0:
            return False
    return height == 0


def check_witness(record, literal=True):
    k, prefix = record["power"], record["prefix"]
    signature = tuple(record["signature"])
    configuration, emitted = cascade_feed(("N",)*k, prefix)
    assert configuration == signature
    assert len(prefix) == 11*k+1 and len(emitted) == 10*k+1
    assert prefix.count("1") == 7*k+1
    residuals = []
    for key in ("zero_suffix", "one_suffix"):
        word = prefix + record[key]
        assert is_dyck(word) and len(word) == 2*record["width"]
        after, output = cascade_feed(configuration, record[key])
        residual = output + cascade_final(after)
        target = emitted + residual
        assert target == binary_power(word, k) and is_dyck(target)
        if literal:
            state = decode_composition(word)[:-1]
            for _ in range(k):
                state = sweep(state)
            assert target == encode_catalan(state)
        residuals.append(residual)
    assert residuals[0].startswith("0") and residuals[1].startswith("1")
    reset, response = cascade_feed(signature, "0"*(3*k+1))
    assert reset == ("N",)*k and len(response) == 4*k+1
    assert residuals[0].startswith(response)
    return response


def audit():
    finite_words = 0
    for length in range(13):
        for bits in product("01", repeat=length):
            word = "".join(bits)
            target = binary_sweep(word)
            assert target == encode_composition(sweep(decode_composition(word)))
            assert inverse_binary_sweep(target) == word
            finite_words += 1
    catalan_states = 0
    for n in range(1, 11):
        for state in states(n):
            assert binary_sweep(encode_catalan(state)) == encode_catalan(sweep(state))
            catalan_states += 1
    records = []
    for k in range(1, 11):
        responses = set()
        for signature in product("SR", repeat=k):
            record = witness(signature)
            response = check_witness(record)
            assert response not in responses
            responses.add(response)
        records.append({"power": k, "physical_width": 7*k+2,
                        "distinct_witnesses": len(responses),
                        "literal_power_comparisons": 2*len(responses),
                        "literal_sweep_evaluations": 2*len(responses)*k,
                        "literal_gate_evaluations": 2*len(responses)*k*(7*k+1)})
    samples = []
    for signature in ("SR"*32, "SSRR"*32, "R"*128):
        record = witness(signature)
        check_witness(record)
        samples.append({"signature": signature, "power": len(signature),
                        "width": record["width"], "control_word": record["control"],
                        "certified_lower_bound": str(1 << len(signature))})
    return {"theorem": "Every deterministic subsequential transducer for A_n^k needs >=2^k states when n>=7k+2",
            "scope": "full output on every Catalan input at the supplied fixed width",
            "finite_composition_words_checked": finite_words,
            "catalan_states_checked": catalan_states,
            "exhaustive_witness_audits": records, "large_constructed_samples": samples,
            "limitations": ["no canonical-period or general counting lower bound",
                            "implicit cascades, circuits, and canonical-only algorithms are outside the theorem",
                            "one supplied witness is constructed in polynomial work without enumerating the family"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2) + "\n")
