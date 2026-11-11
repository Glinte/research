"""Constant-size payload summaries for supplied rightmost-position histories.

These summaries do not construct or certify an unspecified blockless
history. A primitive cycle is a premise of describe_cycle(), not a
consequence of its closed height walk.
"""

from dataclasses import dataclass


def _charge(work, key, value=1):
    if work is not None:
        work[key] = work.get(key,0)+value


@dataclass(frozen=True, slots=True)
class WalkSummary:
    length: int = 0
    drift: int = 0
    minimum: int = 0
    maximum: int = 0
    minimum_visits: int = 0  # Positive times only; the starting vertex is omitted.
    maximum_visits: int = 0
    area: int = 0  # Sum of relative pre-step levels.
    first_maximum: int = 0  # These three fields include both endpoint vertices.
    last_maximum: int = 0
    largest_maximum_gap: int = 0
    merged_image: int = 0
    exceptional_image: int = 1
    merged_top_visits: int = 0  # Pre-step visits of input zero to maximum+1.

    @staticmethod
    def step(delta):
        if type(delta) is not int or delta not in (-1,0,1):
            raise ValueError('a rightmost-position increment must be -1, 0 or 1')
        if delta == -1:
            return WalkSummary(1,-1,-1,0,1,0,0,0,0,0,-1,1)
        if delta == 0:
            return WalkSummary(1,0,0,0,1,1,0,0,1,1,1,0)
        return WalkSummary(1,1,0,1,0,1,0,1,1,0,2,1)

    def _at(self,j):
        if j <= self.maximum:
            return self.merged_image
        if j == self.maximum+1:
            return self.exceptional_image
        return j

    def _ceiling_visits(self,j,ceiling):
        assert ceiling >= self.maximum+1
        if ceiling > self.maximum+1:
            return self.length if j == ceiling else 0
        if j <= self.maximum:
            return self.merged_top_visits
        if j == self.maximum+1:
            return self.length-self.merged_top_visits
        return 0

    def then(self,other,work=None):
        if not isinstance(other,WalkSummary):
            raise TypeError('another walk summary is required')
        _charge(work,'summary_compositions')
        shift = self.drift
        maximum = max(self.maximum,shift+other.maximum)
        minimum = min(self.minimum,shift+other.minimum)
        left_max = self.maximum == maximum
        right_max = shift+other.maximum == maximum
        first = self.first_maximum if left_max else self.length+other.first_maximum
        last = self.length+other.last_maximum if right_max else self.last_maximum
        gap = max(self.largest_maximum_gap if left_max else 0,
                  other.largest_maximum_gap if right_max else 0,
                  self.length+other.first_maximum-self.last_maximum
                  if left_max and right_max else 0)

        def composite(j):
            return shift+other._at(self._at(j)-shift)

        a,b = composite(0),composite(maximum+1)
        maximum_visits = (self.maximum_visits if left_max else 0)+(other.maximum_visits if right_max else 0)
        minimum_visits = (self.minimum_visits if self.minimum == minimum else 0)+(other.minimum_visits if shift+other.minimum == minimum else 0)
        result = WalkSummary(self.length+other.length,shift+other.drift,
                             minimum,maximum,minimum_visits,maximum_visits,
                             self.area+other.area+other.length*shift,
                             first,last,gap,a,b,
                             self._ceiling_visits(0,maximum+1)
                             +other._ceiling_visits(self._at(0)-shift,maximum+1-shift))
        assert a != b and max(a,b) == maximum+1
        assert result.drift <= min(a,b) <= maximum
        assert (a == maximum+1) == (maximum_visits % 2 == 1)
        return result

    def repeated(self,count,work=None):
        if type(count) is not int or count < 0:
            raise ValueError('a nonnegative integer repetition count is required')
        answer,power = WalkSummary(),self
        while count:
            if count & 1:
                answer = answer.then(power,work)
            count //= 2
            if count:
                power = power.then(power,work)
        return answer

    def validate_range(self,start,width):
        if type(width) is not int or width < 1 or type(start) is not int:
            raise ValueError('positive integer blockless width and integer start required')
        if start+self.minimum < 0 or start+self.maximum >= width:
            raise ValueError('the supplied walk leaves the physical range')

    def payload_at(self,position,start,width):
        self.validate_range(start,width)
        if type(position) is not int or not start <= position <= width:
            raise ValueError('the payload must lie in the initial fibre')
        return start+self._at(position-start)

    def fibre_rank(self,start,width):
        self.validate_range(start,width)
        return width-start-self.maximum+1

    def terminal_visits(self,start,width):
        """Pre-step terminal-one visits, conditional on an actual base walk."""
        self.validate_range(start,width)
        if start+self.maximum != width-1:
            return 0
        return self.maximum_visits+int(start == width-1)-int(start+self.drift == width-1)

    def physical_terminal_visits(self,position,start,width):
        """Pre-step visits of a physical lift to its final coordinate."""
        self.payload_at(position,start,width)  # Validate the initial fibre.
        return self._ceiling_visits(position-start,width-start)


def summarize(increments,work=None):
    answer = WalkSummary()
    for delta in increments:
        _charge(work,'input_increments')
        answer = answer.then(WalkSummary.step(delta),work)
    return answer


def describe_cycle(summary,start,width):
    """Describe lifts of a supplied primitive blockless cycle.

    Closure/range are checked. Actual blockless realization and primitive
    period must have been established separately; a repeated height word
    is not a certificate of either property.
    """
    summary.validate_range(start,width)
    if summary.length == 0 or summary.drift != 0:
        raise ValueError('a nonempty closed cycle history is required')
    p,m,q = summary.length,start+summary.maximum,summary.maximum_visits
    if q < 1:
        raise ValueError('a closed history must visit its maximum')
    isolated = width-m-1
    periods = {p:isolated+(2 if q % 2 == 0 else 0)}
    if q % 2:
        periods[2*p] = 1
    periods = {length:count for length,count in periods.items() if count}
    recurrent = p*(width-m+1)
    total = p*(width-start+1)-summary.area
    gap = max(summary.largest_maximum_gap,
              p-summary.last_maximum+summary.first_maximum)
    return dict(base_period=p,maximum_position=m,maximum_visits=q,
                physical_cycles=periods,recurrent_states=recurrent,
                transient_states=total-recurrent,maximum_transient_depth=gap-1)
