# Spectral stability of the Hodgkin-Huxley nerve impulse

In 1952 Hodgkin and Huxley described the impulse that travels along a squid axon by a system of four equations. This repository gives a computer-assisted proof that, at 18.5 °C and with their original constants, the system has a travelling pulse that is **spectrally stable**: the linearised equations have no growing mode, and the only mode that does not decay is a shift of the pulse in time.

**Author:** Cyrus White (whiteshade15). **Full proof:** [PROOF.md](PROOF.md).

> **AI disclosure.** The proof, the programs and the texts were produced by an AI assistant (Claude, by Anthropic) at the author's request, and re-checked by a separate instance of the same assistant acting as reviewer. No human has checked the proof or refereed this work.

## Result

Write K = 2Rθ²C/a, where θ is the speed, a the axon radius, R the axial resistivity and C the membrane capacitance. Time is in ms.

There is a value K* in an explicit interval of width 6.4·10⁻⁷⁴ around 10.438051060101123692… for which the equations have a travelling pulse. For the linearisation L around it, on L²:

1. the essential spectrum lies in {Re λ < -1/10};
2. the only eigenvalue with Re λ ≥ -1/10 is λ = 0;
3. that eigenvalue is algebraically simple.

## What is not proved

- Nonlinear stability, that is, that a slightly disturbed pulse returns to a shifted pulse. Results of J. W. Evans deduce it from the spectrum for nerve axon equations, but we have not read his papers and do not claim it.
- Decay of the linearised flow. We prove a statement about the spectrum only.
- Uniqueness of the speed, even inside the interval.
- Anything about the slow pulse or other temperatures. That this pulse is the "fast" one is a numerical identification.

The weakest points are the last stretch of the wave, after 16 ms, where the error bound on the Evans function reaches about 12 %, and the correctness of the programs, which all rest on one ball-arithmetic library. The AI reviewer recomputed K (about 29 digits), values of the Evans function and the eigenvalue count with separate, non-rigorous programs, and found agreement. Nothing is formalised in a proof assistant.

## Earlier work

- **Existence.** Hastings (1976) and Carpenter (1977) proved existence results involving a small parameter (known to us only through Hendrick's summary). C. Hendrick gave a computer-assisted proof that the pulse exists at 18.5 °C ([doi:10.5281/zenodo.23096253](https://doi.org/10.5281/zenodo.23096253), version 1.0.5, October 2026), stating that stability is not claimed. We prove existence again with our own programs. The published 46 digits agree.
- **Older work on stability.** J. W. Evans and J. Feroe applied the general theory of impulse stability to the Hodgkin-Huxley equations in 1977 and gave numerical estimates ([doi:10.1016/0025-5564(77)90076-1](https://doi.org/10.1016/0025-5564%2877%2990076-1)). H. Ikeda, M. Mimura and T. Tsujikawa studied a version of the equations with small parameters in 1989. They constructed a pulse by singular perturbation and obtained what they call essential information on its stability ([doi:10.1007/BF03167914](https://doi.org/10.1007/BF03167914)). We have read only the abstracts and, for the second paper, a review in zbMATH. Neither describes a proof for the original constants.
- **Plan for stability.** Hendrick's development repository [GENChase](https://github.com/ChaseHendrick/GENChase) contains a detailed plan for the stability proof, dated 27 September 2026 (report on the travelling wave, section 8.3), with a numerical count equal to 1 and the remark that nothing in it is proved yet. It has the same outline as our proof: essential spectrum, large eigenvalues, winding number of an Evans function. The repository also contains unfinished stability programs, which we did not read or use. The plan is earlier than our work, and we read it before writing our programs, which were written separately.
- **Method.** G. Arioli and H. Koch proved existence and nonlinear stability of a pulse of the simpler FitzHugh-Nagumo equations by computer, using an Evans function and the argument principle ([MOX report 62/2013](https://www.mate.polimi.it/biblioteca/add/qmox/62-2013.pdf)). The Evans function goes back to J. W. Evans's papers on nerve axon equations in the 1970s, which we have not read.

We found no earlier proof of stability for the full Hodgkin-Huxley equations with the 1952 constants. The search was by keywords on 1 January 2027 and is not exhaustive.

## Reproduce

Linux on x86-64, `gcc` with OpenMP, FLINT 3.0.1 (`libflint-dev`), Python 3 with `python-flint` and `numpy`. No randomness. About 25 minutes on four cores, 120 MB of disk.

```
sh programs/run.sh > out.txt && diff out.txt programs/expected_output.txt
```

The script stops with a nonzero status if any check fails. One line of the output says `FAIL`: it is a negative control that must fail. With other versions the last printed digits may differ. Recent versions of `gcc` may print harmless warnings when compiling `evans.c`.

## Files

- `PROOF.md`: statement and full proof.
- `programs/tube.c`: rigorous tube around the orbits leaving rest, for all speeds in the interval.
- `programs/block.py`: existence, return to rest, essential spectrum.
- `programs/big.c`: no eigenvalue with |λ| ≥ 70.
- `programs/evans.c`: Evans function along the contour and winding number.
- `programs/hh.h`, `prof.h`, `linser.h`: equations, Taylor series, linearisation.
- `programs/K.txt`: centre of the interval for K. How it was found plays no role in the proof.

## Licence

Apache License 2.0, see [LICENSE](LICENSE) and [NOTICE](NOTICE).

Corrections and pointers to earlier work are welcome: please open an issue.
