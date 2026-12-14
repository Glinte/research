from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from payload_records import WalkSummary,summarize,describe_cycle
from mass_kernel_tape import encode, inverse_bits
from payload_record_audit import audit_width,huge_control,physical_step,project


def position_step(r,s,j):
    if s == r-1:
        return r-1 if j == r else j
    if s == r:
        return r+1 if j == r else r if j == r+1 else j
    return r+2 if j in (r,r+1) else r+1 if j == r+2 else j


class PayloadRecordTests(unittest.TestCase):
    def test_every_short_relative_walk(self):
        for length in range(9):
            for word in product((-1,0,1),repeat=length):
                path = [0]
                for d in word:
                    path.append(path[-1]+d)
                summary = summarize(word)
                low,high = min(path),max(path)
                start,width = -low,high-low+3
                self.assertEqual((summary.minimum,summary.maximum,summary.drift),(low,high,path[-1]))
                self.assertEqual(summary.area,sum(path[:-1]))
                self.assertEqual(summary.minimum_visits,path[1:].count(low))
                self.assertEqual(summary.maximum_visits,path[1:].count(high))
                visits = [t for t,r in enumerate(path) if r == high]
                self.assertEqual((summary.first_maximum,summary.last_maximum),(visits[0],visits[-1]))
                self.assertEqual(summary.largest_maximum_gap,max((b-a for a,b in zip(visits,visits[1:])),default=0))
                outputs = []
                for j in range(start,width+1):
                    expected = j
                    for r,s in zip(path,path[1:]):
                        expected = position_step(start+r,start+s,expected)
                    outputs.append(expected)
                    self.assertEqual(summary.payload_at(j,start,width),expected)
                self.assertEqual(len(set(outputs)),summary.fibre_rank(start,width))
                split = length//2
                self.assertEqual(summarize(word[:split]).then(summarize(word[split:])),summary)
                # The smallest allowed width makes the physical ceiling active.
                width = high-low+1
                for j in range(start,width+1):
                    at,count = j,0
                    for r,s in zip(path,path[1:]):
                        count += at == width
                        at = position_step(start+r,start+s,at)
                    self.assertEqual(summary.physical_terminal_visits(j,start,width),count)
                self.assertEqual(summary.physical_terminal_visits(width+2,start,width+2),length)
                self.assertEqual(summary.physical_terminal_visits(start,start,width+2),0)

    def test_direct_physical_graphs(self):
        for n in range(1,7):
            audit_width(n)

    def test_recount_94(self):
        sample = Path(__file__).with_name("data")/"recount-94.json"
        data = json.loads(sample.read_text())
        self.assertEqual(data["pulses"], 2_723_605_247)
        row = tuple(data["cells"])
        pistons, last = project(row)
        self.assertEqual((last, data["last"], row[0]), (90, 90, 2))
        root = (95,)+(0,)*94
        tape = ((1 << 94)-1) << 94
        for _ in range(1_010):
            self.assertNotEqual(row, root)
            row = physical_step(row)
            tape = inverse_bits(tape)
        self.assertEqual(row, root)
        self.assertEqual(tape, int(encode(pistons), 2))

    @unittest.skipUnless(shutil.which("g++"), "C++17 compiler required")
    def test_direct_pulse_recount(self):
        source = Path(__file__).with_name("payload_record_audit.cpp")
        with tempfile.TemporaryDirectory() as tmp:
            program = Path(tmp)/"direct"
            subprocess.run(["g++", "-std=c++17", "-O3", source, "-o", program],
                           check=True)
            for n in range(1, 23):
                row = (1,)*(n+1)
                expected = []
                while True:
                    last = max(i for i, a in enumerate(row) if a)
                    expected.append(dict(pulses=len(expected), last=last, cells=list(row)))
                    if not last:
                        break
                    row = physical_step(row)
                t = len(expected)-1
                samples = range(t) if n <= 8 else [0, t//2, t-1]
                for k in samples:
                    run = subprocess.run([program, str(n), str(k)], capture_output=True)
                    self.assertEqual(run.returncode, 1)
                    self.assertEqual(json.loads(run.stdout), expected[k])
                got = subprocess.check_output([program, str(n), str(t+1), str(t//2)])
                rows = [json.loads(line) for line in got.splitlines()]
                self.assertEqual(rows, [expected[t//2], expected[t]] if t > 1
                                 else [expected[t]])

    def test_compressed_real_cycle(self):
        row = huge_control()
        self.assertLess(row['work']['summary_compositions'],1000)

    def test_nonzero_drift_powering(self):
        up = WalkSummary.step(1).repeated(10**100)
        down = WalkSummary.step(-1).repeated(10**100)
        path = up.then(down)
        self.assertEqual(path.maximum,10**100)
        self.assertEqual(path.drift,0)
        self.assertEqual(path.area,(10**100)**2)
        self.assertEqual(path.maximum_visits,1)
        self.assertEqual(path.payload_at(0,0,10**100+1),10**100+1)

    def test_terminal_count_convention_and_cycle_profile(self):
        # Root -> extended -> root at width two.
        path = summarize((1,-1))
        self.assertEqual(path.terminal_visits(0,2),1)
        self.assertEqual(describe_cycle(path,0,2),dict(base_period=2,maximum_position=1,
            maximum_visits=1,physical_cycles={4:1},recurrent_states=4,
            transient_states=1,maximum_transient_depth=1))
        self.assertEqual(summarize((-1,)).terminal_visits(1,2),1)
        self.assertEqual(summarize((1,)).terminal_visits(0,2),0)
        with self.assertRaises(ValueError):
            path.payload_at(3,0,2)
        with self.assertRaises(ValueError):
            summarize((-1,)).validate_range(0,2)
        with self.assertRaises(ValueError):
            WalkSummary.step(2)


if __name__ == '__main__':
    unittest.main()
