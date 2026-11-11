"""Exact error-budget bounds and numerical controls with a supplied period.

The sampled Fourier model uses floats and is not a certified exact counter.
It deliberately takes the period as input; it never discovers that period.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from math import cos, floor, pi, sin, tan
from random import Random


def _positive_integer(value, name):
    if type(value) is not int or value < 1:
        raise ValueError(f"{name} must be a positive integer")


def _fraction(value):
    if type(value) not in (int, Fraction):
        raise ValueError("exact integer or Fraction required")
    return Fraction(value)


def _ceil(value):
    return -(-value.numerator // value.denominator)


def root_error_bound(outputs):
    """Rank bound from f_1,...,f_(2p-1); no periodicity is assumed.

    All arithmetic is exact. The result is conditional on these outputs
    coming from one linear recurrence. It does not certify that premise.
    """
    outputs = tuple(_fraction(value) for value in outputs)
    if not outputs or len(outputs) % 2 != 1:
        raise ValueError("an odd, nonempty interval of outputs is required")
    period = (len(outputs) + 1) // 2
    amplitude = abs(outputs[period-1])
    absolute = [abs(value) for value in outputs]
    window = sum(absolute[:period])
    maximum = window
    for start in range(1, period):
        window += absolute[start+period-1] - absolute[start-1]
        maximum = max(maximum, window)
    false_weight = maximum - amplitude
    frobenius_squared = sum((period-abs(t-period))*value**2
                            for t, value in enumerate(outputs, 1))
    trace_bound = _ceil(period*amplitude/maximum) if maximum else 0
    frobenius_bound = (_ceil((period*amplitude)**2/frobenius_squared)
                       if frobenius_squared else 0)
    full_rank = false_weight < amplitude
    return dict(period=period, root_amplitude=amplitude,
                maximum_window_false_weight=false_weight,
                total_absolute_error=sum(absolute)-amplitude
                    + abs(outputs[period-1]-1),
                trace_rank_bound=trace_bound,
                frobenius_rank_bound=frobenius_bound,
                strict_full_rank=full_rank,
                dimension_lower_bound=max(trace_bound, frobenius_bound,
                                          period if full_rank else 0))


def sample_budget(period, epsilon=Fraction(1, 4), failure_bits=8):
    """Conservative integer budget giving failure probability <=2^-b.

    The probability statement is for exact real arithmetic, with the
    period already supplied. It is simultaneous over every time residue.
    """
    _positive_integer(period, "period")
    epsilon = _fraction(epsilon)
    if not 0 < epsilon < Fraction(1, 2):
        raise ValueError("epsilon must lie strictly between zero and 1/2")
    if type(failure_bits) is not int or failure_bits < 0:
        raise ValueError("failure_bits must be a nonnegative integer")
    bands = (period//2).bit_length()
    log_upper = (2*period).bit_length() + failure_bits
    samples = _ceil(Fraction(bands**2*log_upper, 2)/epsilon**2)
    return dict(period=period, epsilon=epsilon, failure_bits=failure_bits,
                bands=bands, logarithm_upper_bound=log_upper,
                samples=samples, dimension_upper_bound=2*samples+2,
                period_supplied=True)


def band_layout(period, band):
    """Return the inclusive folded-frequency interval and unfolded size."""
    _positive_integer(period, "period")
    if type(band) is not int or not 0 <= band < (period//2).bit_length():
        raise ValueError("band out of range")
    low = 1 << band
    high = min(2*low-1, period//2)
    size = 2*(high-low+1) - int(period % 2 == 0 and high == period//2)
    return low, high, size


def band_frequency(period, band, index):
    low, high, size = band_layout(period, band)
    if type(index) is not int or not 0 <= index < size:
        raise ValueError("frequency index out of range")
    width = high-low+1
    return low+index if index < width else period-(low+index-width)


def fourier_coefficient(period, frequency):
    """Floating-point coefficient, evaluated using the smaller angle."""
    _positive_integer(period, "period")
    if type(frequency) is not int or not 1 <= frequency < period:
        raise ValueError("nonzero frequency below the period required")
    distance = min(frequency, period-frequency)
    sign = 1 if frequency <= period//2 else -1
    imaginary = (-sign/(2*period*tan(pi*distance/period))
                 if 2*distance != period else 0.0)
    return complex(-1/(2*period), imaginary)


@dataclass(frozen=True)
class NumericalCounter:
    period: int
    samples: int
    # Conjugate frequencies are combined into one real rotation block.
    terms: tuple

    @property
    def dimension(self):
        return 2 + sum(1 if 2*k == self.period else 2 for k, _ in self.terms)

    def residual(self, time):
        if type(time) is not int or time < 0:
            raise ValueError("a nonnegative integer time is required")
        period = self.period
        value = (period-1)/(2*period)
        for frequency, coefficient in self.terms:
            angle = 2*pi*((frequency*time) % period)/period
            value += coefficient.real*cos(angle) - coefficient.imag*sin(angle)
        return value

    def rounded_count(self, time):
        """Numerical control only; no certified interval arithmetic.

        Keep the integer quotient separate so large times do not lose
        integer bits when the residual is evaluated in floating point.
        """
        if type(time) is not int or time < 0:
            raise ValueError("a nonnegative integer time is required")
        quotient, remainder = divmod(time, self.period)
        return quotient + floor(remainder/self.period + self.residual(remainder) + 0.5)

    def root_output(self, time):
        return 1/self.period + self.residual(time+1) - self.residual(time)


def sample_counter(period, *, seed=0, samples=None, max_samples=1_000_000,
                   epsilon=Fraction(1, 4), failure_bits=8):
    """Build a numerical control. An explicit sample override has no guarantee.

    Restrict numerical periods to 2^40. This cap is not an accuracy proof.
    sample_budget separately accepts arbitrarily large integer periods.
    """
    budget = sample_budget(period, epsilon, failure_bits)
    if period > 2**40:
        raise ValueError("numerical control period exceeds 2^40")
    if type(max_samples) is not int or max_samples < 0:
        raise ValueError("max_samples must be a nonnegative integer")
    if samples is None:
        samples = budget['samples']
    if type(samples) is not int or samples < 0 or (period > 1 and samples == 0):
        raise ValueError("a positive sample count is required for period > 1")
    if samples > max_samples:
        raise TimeoutError("sample budget exceeds explicit construction cap")
    if period == 1:
        if samples:
            raise ValueError("period one has no nonzero frequencies")
        return NumericalCounter(1, 0, ())
    rng = Random(seed)
    bands = budget['bands']
    counts = Counter()
    for _ in range(samples):
        band = rng.randrange(bands)
        size = band_layout(period, band)[2]
        frequency = band_frequency(period, band, rng.randrange(size))
        counts[min(frequency, period-frequency)] += 1
    terms = []
    for frequency, count in sorted(counts.items()):
        size = band_layout(period, frequency.bit_length()-1)[2]
        weight = count*bands*size/samples
        terms.append((frequency, weight*fourier_coefficient(period, frequency)))
    return NumericalCounter(period, samples, tuple(terms))
