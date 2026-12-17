# Problem Solving as Change of Representation

DMS Institute · December 2026

## Abstract

Problem solving is the search for a low-cost path of operations through a representation space, where changing representation is itself one of the operations. This account explains why good definitions aid problem solving and why solutions that leave behind no reusable representations have limited value.

## Prior work

Pólya (1945) treated restating a problem as a central heuristic. Newell and Simon (1972) modeled problem solving as search from an initial state to goal states using operators in a problem space. Simon (1969) wrote that "solving a problem simply means representing it so as to make the solution transparent." This paper builds on these ideas and adds a total-cost criterion for choosing representations, detours as parts of geodesics, definitions as sources of constraints, and a distinction between the answer, the path and the reusable representations a solution produces.

## Problems and solutions

A representation space is a set of states (configurations of models or motifs) together with the operations its rules permit: multiplying numbers, evaluating a derivative, applying a conservation law. It is the dynamics space of a motif system.

A problem is a start state in such a space plus constraints. Endpoint constraints say what the final state must satisfy. Path constraints say what may be passed through or spent, and act as obstacles. A solution is a sequence of permitted operations from the start state that satisfies both. The answer is the final state; the solution is the path.

A problem is answerable when some path reaches a state satisfying the constraints. It is underdetermined when many end states satisfy them, and overdetermined when none do. A goal that seems vague usually has inherited constraints: expanding the definitions of its terms makes them explicit. "Realistic" expands into matching a real system's laws and observables within a tolerance.

## Reasoning as geodesic search

Reasoning is the search for short steps that bring the state closer to the goal. The best solution is the lowest-cost satisfying path, a geodesic of the space. Where there are obstacles, the geodesic may move away from the goal before returning, so apparent detours are part of the shortest path, not departures from it.

There is no separate problem space and solution space. There is only the current representation space, in which the problem is a state, the goal is a region and the solution is a path. Usually the metric and obstacles are not known in advance, so reasoning includes searching for the geodesic.

## Changing representation

Translating a word problem into equations is an operation in a larger space whose states include representations. A change of representation pays off because it gives access to operations the original space lacks: logarithms turned multiplication into addition, and writing a quantity as a function makes differentiation available. Asking what something *means* is a search for such a space. External memory, such as writing on a whiteboard, enlarges the state that can be held and operated on, and so opens paths that were unavailable.

To define a concept is to map it into a space of primitives whose operations are known. This is why good definitions aid problem solving: they turn a concept that can only be pointed at into constraints on which operations can act. A definition is better the more it makes tractable.

## Optimal representation

The best representation for a problem minimizes the total expected cost of a correct answer:

$$C = C_{\text{in}} + \sum_i c_i + C_{\text{out}} + C_{\text{error}}$$

Here $C_{\text{in}}$ and $C_{\text{out}}$ are the costs of translating into and out of the space, $c_i$ is the compute or energy cost of each operation, and $C_{\text{error}}$ is the expected cost of detecting and correcting mistakes. Operation costs depend on the physical system doing the solving, so the optimum depends on both problem and solver. The cost of building a new space is shared across every problem it makes cheap. Grothendieck's work is the extreme case: new spaces were built at great cost, and many hard results then became short.

## Consequences

A solution has three kinds of value: the answer, the path, and the new representations and operations the path introduces. The third transfers to other problems. A machine-generated proof that is correct but introduces no reusable representations delivers the first two and little of the third, which is why such results can satisfy a problem instance without advancing its field. The gap can be closed when the path contains reusable structure: extract its representations, name them as definitions, and teach them by the shortest route from what a learner already knows.

If solving is a search for low-cost representations and paths, intelligence can be characterized in part as the capacity to find or build them. How that search proceeds remains the open problem.

## References

- Newell, A., and Simon, H. A. (1972). *Human Problem Solving*. Prentice-Hall.
- Pólya, G. (1945). *How to Solve It*. Princeton University Press.
- Simon, H. A. (1969). *The Sciences of the Artificial*. MIT Press.
