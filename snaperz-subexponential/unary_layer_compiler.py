"""Output-aware unary cascades compiled one layer at a time.

Each layer inspects at most four local states. Emitted words are shared
binary grammars; their actual construction, queries, and storage are
capped and charged. There is no polynomial grammar-size claim.
"""

from dataclasses import dataclass

from annotated_circuit_obstruction import ExtractionBudget, WordGrammar
from binary_sweep_transducer import FINAL, TRANSITIONS
from unary_dyadic import STATES


class CompilerLimit(Exception):
    """A resource cap is inconclusive, not a failed mathematical identity."""

    def __init__(self, reason, statistics=None):
        super().__init__(reason)
        self.statistics = statistics


class Ledger:
    def __init__(self, limit):
        if type(limit) is not int or limit < 1:
            raise ValueError('positive integer work cap required')
        self.limit, self.total, self.counts = limit, 0, {}

    def charge(self, name, count=1):
        if self.total + count > self.limit:
            raise CompilerLimit('selected-work cap exhausted',
                                dict(selected_work=self.total, work=dict(self.counts)))
        self.total += count
        self.counts[name] = self.counts.get(name, 0) + count


class BinaryGrammar(WordGrammar):
    """Reuse the existing concatenation DAG, adding exact sweep summaries."""

    def __init__(self, work, max_nodes):
        if type(max_nodes) is not int or max_nodes < 1:
            raise ValueError('positive integer node cap required')
        super().__init__(max_nodes)
        self.work, self.zeros, self.minimum, self.depths = work, [], [], []
        self.responses = {}

    def _node(self, key, value):
        if key in self._intern:
            self.work.charge('intern_hits')
            return self._intern[key]
        self.work.charge('grammar_nodes')
        try:
            index = super()._node(key, value)
        except ExtractionBudget as error:
            raise CompilerLimit(str(error)) from error
        if value.symbol is not None:
            self.zeros.append(int(value.symbol == 0))
            self.minimum.append(-1 if value.symbol == 0 else 0)
            self.depths.append(0)
        else:
            a, b = value.left, value.right
            self.zeros.append(self.zeros[a] + self.zeros[b])
            balance = self.nodes[a].length - 2 * self.zeros[a]
            self.minimum.append(min(self.minimum[a], balance + self.minimum[b]))
            self.depths.append(1 + max(self.depths[a], self.depths[b]))
        return index

    def terminal(self, symbol):
        if type(symbol) is not int or symbol not in (0, 1):
            raise ValueError('binary symbol required')
        return super().terminal(symbol)

    def join_many(self, roots):
        roots = [root for root in roots if root is not None]
        while len(roots) > 1:
            roots = [self.join(roots[i], roots[i + 1] if i + 1 < len(roots) else None)
                     for i in range(0, len(roots), 2)]
        return roots[0] if roots else None

    def word(self, word):
        if not isinstance(word, str) or set(word) - {'0', '1'}:
            raise ValueError('binary word required')
        self.work.charge('literal_symbols', len(word))
        return self.join_many(self.terminal(int(bit)) for bit in word)

    def power(self, root, repetitions):
        if type(repetitions) is not int or repetitions < 0:
            raise ValueError('nonnegative integer repetition count required')
        result = None
        while repetitions and root is not None:
            self.work.charge('power_bits')
            if repetitions & 1:
                result = self.join(result, root)
            repetitions //= 2
            if repetitions:
                root = self.join(root, root)
        return result

    def feed(self, state, root):
        """Return (final state, emitted grammar), without terminal flushing."""
        if state not in STATES:
            raise ValueError('sweep state required')
        if root is None:
            self.work.charge('empty_feeds')
            return state, None
        pending = [(state, root, 0)]
        while pending:
            before, index, phase = pending[-1]
            self.work.charge('feed_frames')
            key = before, index
            if key in self.responses:
                pending.pop()
                continue
            node = self.nodes[index]
            if node.symbol is not None:
                emitted, after = TRANSITIONS[before][str(node.symbol)]
                self.responses[key] = after, self.word(emitted)
                pending.pop()
            elif phase == 0:
                pending[-1] = before, index, 1
                pending.append((before, node.left, 0))
            elif phase == 1:
                middle, _ = self.responses[before, node.left]
                pending[-1] = before, index, 2
                pending.append((middle, node.right, 0))
            else:
                middle, left = self.responses[before, node.left]
                after, right = self.responses[middle, node.right]
                self.responses[key] = after, self.join(left, right)
                pending.pop()
        return self.responses[state, root]

    def zero_count(self, root):
        return 0 if root is None else self.zeros[root]

    def select_zero(self, root, rank):
        if type(rank) is not int or not 0 <= rank < self.zero_count(root):
            raise IndexError('zero rank outside word')
        index, offset = root, 0
        while True:
            self.work.charge('select_nodes')
            node = self.nodes[index]
            if node.symbol is not None:
                return offset
            if rank < self.zeros[node.left]:
                index = node.left
            else:
                rank -= self.zeros[node.left]
                offset += self.nodes[node.left].length
                index = node.right

    def slice(self, root, start, stop):
        if (type(start) is not int or type(stop) is not int
                or not 0 <= start <= stop <= self.length(root)):
            raise ValueError('invalid substring interval')
        pieces, pending = [], [(root, start, stop)]
        while pending:
            index, left, right = pending.pop()
            self.work.charge('slice_nodes')
            if left == right:
                continue
            node = self.nodes[index]
            if left == 0 and right == node.length:
                pieces.append(index)
                continue
            length = self.nodes[node.left].length
            if right > length:
                pending.append((node.right, max(0, left - length), right - length))
            if left < length:
                pending.append((node.left, left, min(right, length)))
        return self.join_many(pieces)

    def trim_ones(self, root):
        count = self.zero_count(root)
        return self.slice(root, 0, self.select_zero(root, count - 1) + 1) if count else None

    def is_dyck(self, root):
        return root is None or (self.length(root) == 2 * self.zeros[root] and self.minimum[root] >= 0)

    def materialize(self, root, max_symbols=1000000):
        if type(max_symbols) is not int or max_symbols < 0:
            raise ValueError('nonnegative materialization cap required')
        if self.length(root) > max_symbols:
            raise CompilerLimit('explicit output cap exhausted')
        self.work.charge('materialized_symbols', self.length(root))
        return super().materialize(root, max_symbols)


@dataclass(frozen=True)
class Layer:
    preperiod: int
    period: int
    prefix: int | None
    loop: int | None
    loop_state: str | None
    transient_cycles: int
    cycle_multiplier: int


@dataclass(frozen=True)
class CatalanEndpoint:
    grammar: BinaryGrammar
    root: int | None

    @property
    def width(self):
        return self.grammar.zero_count(self.root)

    def at(self, coordinate):
        if type(coordinate) is not int or not 0 <= coordinate < self.width:
            raise IndexError('coordinate outside erasure endpoint')
        previous = self.grammar.select_zero(self.root, coordinate - 1) if coordinate else -1
        return self.grammar.select_zero(self.root, coordinate) - previous - 1

    def materialize(self, max_width=10000):
        if type(max_width) is not int or max_width < 0:
            raise ValueError('nonnegative width cap required')
        if self.width > max_width:
            raise CompilerLimit('explicit endpoint cap exhausted')
        bits = self.grammar.materialize(self.root, 2 * max_width)
        result, run = [], 0
        for bit in bits:
            if bit:
                run += 1
            else:
                result.append(run)
                run = 0
        assert run == 0
        return tuple(result)


@dataclass(frozen=True)
class OrdinaryInterval:
    endpoint: CatalanEndpoint
    clock: int
    terminal_visits: int

    @property
    def terminal_parity(self):
        return self.terminal_visits % 2


class LayerCompiler:
    def __init__(self, word, depth, *, configuration=None,
                 max_nodes=1000000, max_work=20000000):
        self.work = Ledger(max_work)
        if type(depth) is not int or depth < 0:
            raise ValueError('nonnegative integer depth required')
        self.work.charge('initial_states', depth)
        self.initial = ('N',) * depth if configuration is None else tuple(configuration)
        if len(self.initial) != depth or any(s not in STATES for s in self.initial):
            raise ValueError('one valid initial state per layer required')
        self.grammar = BinaryGrammar(self.work, max_nodes)
        self.input = self.grammar.word(word)
        self.catalan_neutral = self.grammar.is_dyck(self.input) and all(s == 'N' for s in self.initial)
        self.layers = [Layer(0, 1, None, self.input, None, 0, 1)]
        self._remainders = {}
        try:
            for initial in self.initial:
                self._extend(initial)
        except CompilerLimit as error:
            error.statistics = dict(requested_depth=depth, **self.statistics())
            raise

    def _extend(self, initial):
        self.work.charge('compiled_layers')
        old, grammar = self.layers[-1], self.grammar
        state, prefix = grammar.feed(initial, old.prefix)
        seen, outputs = {}, []
        while state not in seen:
            self.work.charge('local_cycle_states')
            seen[state] = len(outputs)
            state, output = grammar.feed(state, old.loop)
            outputs.append(output)
        transient, multiplier = seen[state], len(outputs) - seen[state]
        assert multiplier in (1, 2) and transient <= (3 if multiplier == 1 else 1)
        prefix = grammar.join(prefix, grammar.join_many(outputs[:transient]))
        loop = grammar.join_many(outputs[transient:])
        period = old.period * multiplier
        assert grammar.length(loop) == grammar.length(self.input) * period
        self.layers.append(Layer(old.preperiod + transient * old.period, period,
                                 prefix, loop, state, transient, multiplier))

    @property
    def depth(self):
        return len(self.layers) - 1

    def loop_response(self, layer, copies):
        """Last-layer state and output during part of an eventual copy loop."""
        if (type(layer) is not int or not 0 <= layer <= self.depth
                or type(copies) is not int or not 0 <= copies <= self.layers[layer].period):
            raise ValueError('invalid layer or loop-prefix length')
        key, pending = (layer, copies), []
        while (layer, copies) not in self._remainders:
            self.work.charge('loop_prefix_frames')
            current = self.layers[layer]
            if copies == 0:
                self._remainders[layer, copies] = current.loop_state, None
                break
            if copies == current.period:
                self._remainders[layer, copies] = current.loop_state, current.loop
                break
            previous = self.layers[layer - 1]
            whole, remainder = divmod(copies, previous.period)
            pending.append((layer, copies, whole, remainder))
            layer, copies = layer - 1, remainder
        for layer, copies, whole, remainder in reversed(pending):
            previous = self.layers[layer - 1]
            incoming = self.grammar.join(self.grammar.power(previous.loop, whole),
                                         self._remainders[layer - 1, remainder][1])
            self._remainders[layer, copies] = self.grammar.feed(self.layers[layer].loop_state, incoming)
        return self._remainders[key]

    def loop_prefix(self, layer, copies):
        return self.loop_response(layer, copies)[1]

    def raw(self, copies):
        """Output after a finite number of input copies, without any flushing."""
        if type(copies) is not int or copies < 0:
            raise ValueError('nonnegative integer copy count required')
        layer, pending = self.depth, []
        while copies < self.layers[layer].preperiod:
            self.work.charge('prefix_query_layers')
            pending.append(layer)
            layer -= 1
        record = self.layers[layer]
        whole, remainder = divmod(copies - record.preperiod, record.period)
        root = self.grammar.join_many((record.prefix, self.grammar.power(record.loop, whole),
                                       self.loop_prefix(layer, remainder)))
        for layer in reversed(pending):
            _, root = self.grammar.feed(self.initial[layer - 1], root)
        return root

    def erasure(self, copies):
        """G^depth(D^copies) for a Dyck input block and neutral initial states."""
        if not self.catalan_neutral:
            raise ValueError('erasure decoding requires a Dyck block and neutral layers')
        root = self.grammar.trim_ones(self.raw(copies))
        assert self.grammar.is_dyck(root)
        return CatalanEndpoint(self.grammar, root)

    def configuration(self, copies):
        """Actual cascade configuration after a finite number of input copies."""
        if type(copies) is not int or copies < 0:
            raise ValueError('nonnegative integer copy count required')
        result = []
        if copies >= self.layers[-1].preperiod:
            for layer in range(1, self.depth + 1):
                self.work.charge('configuration_layers')
                record = self.layers[layer]
                remainder = (copies - record.preperiod) % record.period
                result.append(self.loop_response(layer, remainder)[0])
        else:
            root = self.grammar.power(self.input, copies)
            for initial in self.initial:
                self.work.charge('configuration_layers')
                state, root = self.grammar.feed(initial, root)
                result.append(state)
        return tuple(result)

    def ordinary(self, copies):
        """A^depth(D^copies), elapsed time, and post-sweep terminal visits.

        Flushing each layer reconstructs that ordinary sweep's boundary
        state. Exactly the adjusted R states contribute terminal ones.
        """
        if not self.catalan_neutral:
            raise ValueError('ordinary decoding requires a Dyck block and neutral layers')
        raw, configuration = self.raw(copies), self.configuration(copies)
        tail, visits = None, 0
        for state in configuration:
            self.work.charge('flush_layers')
            adjusted, emitted = self.grammar.feed(state, tail)
            assert adjusted in ('N', 'R')
            visits += adjusted == 'R'
            tail = self.grammar.join(emitted, self.grammar.word(FINAL[adjusted]))
        root = self.grammar.join(raw, tail)
        assert self.grammar.is_dyck(root)
        return OrdinaryInterval(CatalanEndpoint(self.grammar, root), self.depth, visits)

    def statistics(self):
        record = self.layers[-1]
        return dict(depth=self.depth, preperiod=record.preperiod, period=record.period,
                    nodes=len(self.grammar.nodes), response_entries=len(self.grammar.responses),
                    remainder_entries=len(self._remainders), selected_work=self.work.total,
                    work=dict(self.work.counts), prefix_bits=self.grammar.length(record.prefix),
                    loop_bits=self.grammar.length(record.loop),
                    prefix_depth=0 if record.prefix is None else self.grammar.depths[record.prefix],
                    loop_depth=0 if record.loop is None else self.grammar.depths[record.loop])
