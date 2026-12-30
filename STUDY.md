# Is dark energy changing? A scalar field tested against real data

*By Renato Moura Cavalcanti da Silva · An amateur study · December 29, 2026 · [Code and data](README.md)*

> **Please read this first.** This is a learning project, not peer-reviewed research. The model is not new: professional cosmologists have already tested it. The study was developed with an AI assistant (Claude, by Anthropic), which derived the model, wrote the code and drafted the text at my request.

A scalar field explains the data slightly better than a cosmological constant, but not well enough to claim that it exists. The signal is about 2 sigma, and physics only announces a discovery at 5.

## Contents

- [Understanding the study](#understanding-the-study) (no equations)
- [Result](#result)
- [1. How the universe expands](#1-how-the-universe-expands)
- [2. The model: a field rolling down a slope](#2-the-model-a-field-rolling-down-a-slope)
- [3. Calculations by hand](#3-calculations-by-hand)
- [4. The real data](#4-the-real-data)
- [5. The test](#5-the-test)
- [6. What would kill the model, and what it does not solve](#6-what-would-kill-the-model-and-what-it-does-not-solve)
- [7. The program](#7-the-program)
- [8. Conclusion](#8-conclusion)
- [References](#references)

## Understanding the study

This section explains the whole work without equations. The calculations and the data come in the sections that follow.

### What it is about

The universe is growing: galaxies are moving away from each other. Gravity was expected to slow this growth, as it slows a ball thrown upwards. In 1998, astronomers found the opposite: the growth is speeding up.

The cause of this acceleration was named **dark energy**. It makes up about 69% of all the energy in the universe, and nobody knows what it is.

It was not always so. In the beginning, matter was almost everything, and gravity slowed the growth. As the universe grows, matter spreads out and thins, but dark energy hardly dilutes. So its share only increases. The chart shows this change of command, computed with the best fit of the model:

![Share of the energy of the universe made of matter and of dark energy, from the beginning to 30 billion years. Today 69% is dark energy](figures/composition.png)

Two ideas compete:

- **It is constant.** It would be a fixed property of space itself, the same yesterday, today and always. This is the standard explanation, called the cosmological constant.
- **It changes over time.** It would be something that loses strength very slowly. This is the idea tested here.

The question of the study is: **do today's data show that dark energy is changing?**

### The theory

Think of a ball on the ground. The height of the ball stands for the amount of dark energy in each piece of space.

On flat ground, the ball stays where it is, and dark energy is constant. On a slope, the ball rolls down, and dark energy weakens.

![A ball at rest on flat ground, with constant dark energy, next to a ball rolling down a slope, with weakening dark energy](figures/ball_and_slope.png)

The growth of the universe acts like a thick liquid that holds the ball back. In the past the universe grew much faster, and the ball was practically stuck. It only started to move noticeably in the last few billion years.

Everything comes down to one number, the steepness of the slope, called λ (lambda). If λ is zero, the standard explanation is right. If it is greater than zero, dark energy changes.

The ball is only a comparison. Nothing rolls through space: what changes is the value of a field, a number that exists everywhere, like the temperature in a room.

### The method

To look far away is to look into the past, because light takes time to reach us. By measuring larger and larger distances, we can reconstruct the history of the growth of the universe. The study uses three kinds of measurement:

- **Galaxies:** they keep a typical distance from each other, which works as a ruler.
- **Supernovae:** these are exploding stars with similar brightness. Like identical lamps, the fainter they look, the farther away they are.
- **Primordial light:** this is the oldest light there is, released 380,000 years after the beginning of the universe.

With these measurements, the test has four steps:

1. The computer works out what the universe would be like for each steepness of the slope.
2. It compares the predicted distances with the measured ones and adds up the errors into a score. The lower the score, the better.
3. It does the same for the cosmological constant and compares the scores. The model with more adjustable knobs pays a penalty, because extra knobs always help to get things right.
4. It creates 600 fake universes in which dark energy is constant, and counts how often chance mimics the signal.

### The results

**The slope did slightly better than the flat ground.** The steepness that best matches the data is λ = 0.67. With it, dark energy would be about 8% weaker today than 8 billion years ago.

**The advantage is too small to celebrate.** Chance mimicked the signal in 20 of the 600 fake universes. It is a surprise similar to getting five heads in a row with a coin: rare, but it happens. To announce a discovery, physics asks for something like twenty heads in a row.

**The hint comes from the supernovae.** Without them, the best steepness is zero, and the standard explanation wins. If there is a calibration error in the supernovae, the signal may disappear.

### Words used below

| Term | In plain words |
| --- | --- |
| Scalar field | a number that exists at every point in space and can change over time |
| λ (lambda) | the steepness of the slope; zero means constant dark energy |
| w | the "signature" of dark energy; it is −1 if dark energy is constant |
| z (redshift) | how much light was stretched on its way; the larger, the farther and the older |
| H₀ | how fast the universe is growing today |
| Chi-square | the error score of a model; lower is better |
| AIC and BIC | the error score plus a penalty for extra knobs |
| Sigma | the size of the surprise; 2 is a weak hint, 5 is a discovery |
| w0–wa curve | a flexible curve with no theory behind it, used for comparison |

## Result

| Model | Extra parameters | Chi-square | Difference | Difference with AIC | Difference with BIC | w today |
| --- | --- | --- | --- | --- | --- | --- |
| Cosmological constant | 0 | 1650.25 | 0 | 0 | 0 | −1 |
| **Scalar field (this model)** | 1 | 1646.33 | −3.92 | −1.92 | +3.59 | −0.933 |
| Flexible w0–wa curve | 2 | 1639.48 | −10.78 | −6.78 | +4.25 | −0.821 |

Data: DESI DR2, compressed CMB and DES-Dovekie supernovae. AIC and BIC add a penalty per extra parameter: 2 points for AIC and 7.5 for BIC. AIC slightly favors the field; BIC, which is stricter, prefers the constant.

- **The steepness of the slope** that fits best is λ = 0.67, with a 95% range from 0.14 to 0.94.
- **The signal depends on the supernovae.** Without them, the best value is λ = 0, the cosmological constant itself.
- **Chance is still a viable explanation.** Out of 600 simulated universes with constant dark energy, 20 (3.3%) mimicked the signal.

## 1. How the universe expands

The expansion obeys an energy balance: the more stuff there is in space, the faster it grows.

**The scale factor.** Call *a* the size of the universe compared with today. Today *a* = 1; when everything was half as far apart, *a* = 0.5. Light traveling through space is stretched along with it, and astronomers measure this stretching with *z*:

```math
a = \frac{1}{1+z}
```

**The speed.** *H* measures how much the universe grows per unit of time, relative to its own size. The dot means "change per second":

```math
H = \frac{\dot a}{a}
```

**The energy balance.** Picture a sphere of radius *a* and density ρ, with a galaxy at its edge. The energy of motion minus the energy of gravitational attraction is constant. In a flat universe, that constant is zero:

```math
\frac{1}{2}\dot a^2 - \frac{G M}{a} = 0, \qquad M = \frac{4\pi}{3}\rho a^3
```

Substitute *M* and divide by *a*²/2. The result is the Friedmann equation, which general relativity confirms:

```math
H^2 = \frac{8\pi G}{3}\,\rho
```

**How each ingredient dilutes.** The energy inside a volume *V* is ρ*V*. When the volume grows, the pressure *p* does work and the energy changes by −*p* d*V*. With *V* = *a*³ and the shorthand *w* = *p*/ρ (in units where the speed of light is 1):

```math
\frac{d(\rho a^3)}{dt} = -p\,\frac{d(a^3)}{dt} \;\;\Rightarrow\;\; \dot\rho = -3H(1+w)\rho \;\;\Rightarrow\;\; \rho \propto a^{-3(1+w)}
```

| Ingredient | w | Density when the universe doubles in size |
| --- | --- | --- |
| Matter (ordinary and dark) | 0 | falls to 1/8 |
| Light | 1/3 | falls to 1/16 |
| Cosmological constant Λ | −1 | does not change |

The case *w* = −1 is the standard model. The question here is whether *w* is exactly −1 or only looks like it.

## 2. The model: a field rolling down a slope

Dark energy is treated here as a field φ, a number that exists at every point in space and changes slowly over time. A useful image is a ball rolling down a slope inside a thick liquid.

**Energy and pressure.** The field has energy of motion, *K*, and energy of position on the slope, *V*(φ). General relativity gives:

```math
K = \tfrac{1}{2}\dot\phi^2, \qquad \rho_\phi = K + V, \qquad p_\phi = K - V, \qquad w = \frac{K - V}{K + V}
```

With the ball at rest, *K* = 0 and *w* = −1: the field imitates the cosmological constant. With the ball moving, *w* is greater than −1. Since *K* is never negative, **this model forbids *w* below −1**. That prohibition is what makes it possible to rule the model out.

**Equation of motion.** By the dilution rule of section 1, the energy of the field falls like this:

```math
\frac{d}{dt}\left(\tfrac{1}{2}\dot\phi^2 + V\right) = -3H\,(\rho_\phi + p_\phi) = -3H\,\dot\phi^2
```

Take the derivative on the left and divide everything by the speed of the field:

```math
\ddot\phi + 3H\dot\phi + \frac{dV}{d\phi} = 0
```

The first term is the acceleration of the ball. The second is friction, caused by the expansion. The third is the steepness of the slope.

**The shape of the slope.** The shape adopted is the exponential, with φ measured in units of the reduced Planck mass:

```math
V(\phi) = V_0\, e^{-\lambda \phi}
```

There are three reasons for this choice:

- λ is the relative steepness of the slope, and it is the only new parameter.
- With λ = 0 the slope is flat, and the standard model comes back exactly.
- *V*₀ does not count as an extra parameter, because it is fixed by requiring the universe to be flat today.

**The form the computer solves.** Time is replaced by *N* = ln *a*, which is 0 today and about −7 at the epoch of the oldest light. The prime means change in *N*. *R* is the density of matter, light and neutrinos, and *U* is that of *V*, both divided by today's critical density:

```math
E^2 = \frac{H^2}{H_0^2} = \frac{R + U}{1 - \phi'^2/6}
```

```math
\phi'' + \left(3 + \frac{E'}{E}\right)\phi' - \frac{3\lambda U}{E^2} = 0, \qquad \frac{E'}{E} = \frac{R'}{2E^2} - \frac{\phi'^2}{2}
```

The field starts at rest. In the young universe *H* is huge and friction freezes it; it only thaws once matter has thinned out. That is why the change in *w* shows up late in the story.

**The predicted future.** When dark energy dominates everything, *w* tends to a fixed value, as long as λ is less than √3:

```math
w_{\mathrm{future}} = -1 + \frac{\lambda^2}{3}
```

The expansion keeps accelerating forever if λ is less than √2 ≈ 1.41.

## 3. Calculations by hand

Three calculations let you check the program without trusting it. The inputs come from the best fit: λ = 0.666, matter = 30.94% and *H*₀ = 67.29 km/s per megaparsec.

**Calculation 1: how much energy there is in space.** Converted to "per second", *H*₀ = 2.181 × 10⁻¹⁸. The Friedmann equation, solved for the density, gives:

```math
\rho = \frac{3H_0^2}{8\pi G} = \frac{3\,(2.181\times10^{-18})^2}{8\pi\,(6.674\times10^{-11})} = 8.5\times10^{-27}\ \mathrm{kg/m^3}
```

This is about 5 hydrogen atoms per cubic meter, everything included. Dark energy accounts for 69% of it.

**Calculation 2: the value of *w* today.** There is an approximate formula for fields that have just thawed, published by Scherrer and Sen [6]. Ω is the share of dark energy, 0.6905:

```math
1 + w = \frac{\lambda^2}{3}\left[\frac{1}{\sqrt{\Omega}} - \left(\frac{1}{\Omega}-1\right)\,\mathrm{artanh}\,\sqrt{\Omega}\right]^2
```

1. √Ω = 0.8310, and artanh(0.8310) = 1.1912.
2. The bracket is 1.2034 − 0.4482 × 1.1912 = 0.6695, which squared gives 0.4482.
3. λ²/3 = 0.1480. So 1 + *w* = 0.1480 × 0.4482 = 0.0663.
4. Result: ***w* = −0.9337**. The computer, which solves the full equation, gives −0.9330.

**Calculation 3: a prediction against a real measurement.** At *z* = 0.934, DESI measured the distance *c*/*H* divided by the sound ruler: 17.64 ± 0.20. For the cosmological constant, with matter = 0.3024, *H*₀ = 68.21 and a ruler of 147.7 megaparsecs:

1. *E*² = 0.3024 × 1.934³ + 0.6976 = 2.885, so *E* = 1.699.
2. *H* = 68.21 × 1.699 = 115.9 km/s per megaparsec.
3. *c*/*H* = 299,792 ÷ 115.9 = 2,588 megaparsecs, which divided by 147.7 gives **17.52**.
4. In units of the uncertainty, the error is (17.52 − 17.64) ÷ 0.20 = −0.6.

The same calculation with the scalar field gives **17.44**, or −1.0 uncertainty. At this single point the cosmological constant does better. That is why the test uses all the points at once.

## 4. The real data

All the data are public, and all of them measure the same thing: distances at different epochs of the universe.

| Data | What it measures | Amount | Source |
| --- | --- | --- | --- |
| DESI DR2 | typical separation between galaxies, used as a ruler | 13 measurements, z from 0.3 to 2.3 | [files](https://github.com/CobayaSampler/bao_data), [1] |
| Primordial light (CMB) | the same ruler, seen 380,000 years after the beginning | 3 summary numbers | appendix A of [1] |
| DES-Dovekie (main) | brightness of supernovae | 1,820 supernovae | [files](https://github.com/CobayaSampler/sn_data), [2] |
| Pantheon+ (cross-check) | brightness of supernovae | 1,590 measurements | [files](https://github.com/PantheonPlusSH0ES/DataRelease), [3] |
| Union3 (cross-check) | brightness of supernovae | 22 summary points | [files](https://github.com/CobayaSampler/sn_data), [4] |

**From theory to measurement.** The light of a galaxy crosses a space that grows along the way. Adding up the stretches, the distance is:

```math
D_M(z) = c\int_0^z \frac{dz'}{H(z')}, \qquad D_H(z) = \frac{c}{H(z)}
```

- **Galaxies:** the prediction is $D_M$ or $D_H$ divided by the sound ruler, about 148 megaparsecs.
- **Primordial light:** the prediction is the angle of the ruler in the sky.
- **Supernovae:** the prediction is the brightness, which falls with distance:

```math
\mu = 5\log_{10}\left[(1+z)\,D_M(z)\right] + \mathrm{constant}
```

The constant is left free, because nobody knows the absolute brightness of supernovae precisely enough. Only the shape of the curve enters the test.

## 5. The test

**The criterion.** For each measurement, take the distance between prediction and data in units of the uncertainty, square it, and add everything up:

```math
\chi^2 = \sum_i \left(\frac{\mathrm{predicted}_i - \mathrm{measured}_i}{\mathrm{uncertainty}_i}\right)^2
```

The program uses the full version of this sum, which accounts for uncertainties that are linked to each other. It varies the parameters until it finds the smallest total.

**Is the program right?** Before testing the model, it repeated calculations already published by DESI [1], comparing the w0–wa curve with the constant. All five values match:

| Data used | Difference published by DESI | Difference in this program |
| --- | --- | --- |
| DESI | −4.7 | −4.66 |
| DESI + compressed primordial light | −8.0 | −8.01 |
| DESI + Pantheon+ | −4.9 | −4.90 |
| DESI + Union3 | −10.1 | −10.06 |
| DESI + DESY5 | −13.6 | −13.57 |

The command `python dark_energy.py --check` repeats the first four rows. The last one used the DESY5 catalog, which the program does not download.

**What each data set says about λ.** The three curves with supernovae have a minimum below zero, between λ = 0.6 and 0.8. The curve without supernovae never goes down: galaxies and primordial light alone do not ask for the field.

![Chi-square as a function of lambda for four data sets](results/lambda_by_dataset.png)

**How *w* changes over time.** The field starts at −1 and rises to −0.93 today. The flexible curve wants something else: to stay below −1 in the past, which the field cannot do. This extra freedom is what improves its fit.

![Value of w over time in the three models](results/w_of_dark_energy.png)

**The DESI distances.** The two points farthest from the constant are at *z* = 0.51 and *z* = 0.71, in the radial direction. The field reaches them only in part.

![Distances measured by DESI divided by the prediction of the cosmological constant](results/desi_distances.png)

**The strength of chance.** The program created 600 fake universes in which dark energy is constant and repeated the fit in each one. In 20 of them the field looked better by 3.92 points or more, by luck alone.

![Chi-square improvement in 600 simulated universes](results/simulated_universes.png)

### Complete results, by data set

All sets include the DESI galaxies and the primordial light. Negative values favor the scalar field over the cosmological constant:

| Supernovae used | Best λ | 95% range of λ | Difference in chi-square | Difference with AIC | Difference with BIC | w today |
| --- | --- | --- | --- | --- | --- | --- |
| DES-Dovekie | 0.67 | 0.14 to 0.94 | −3.92 | −1.92 | +3.59 | −0.933 |
| Pantheon+ | 0.62 | 0.02 to 0.87 | −2.57 | −0.57 | +4.81 | −0.942 |
| Union3 | 0.80 | 0.09 to 1.09 | −3.69 | −1.69 | −0.05 | −0.905 |
| None | 0 | 0 to 0.84 | 0 | +2.00 | +2.77 | −1 |

By AIC, the advantage of the field always stays below 2 points, which is little. By BIC, it loses in three cases and ties with Union3.

Negative values favor the flexible w0–wa curve over the cosmological constant:

| Supernovae used | w0 | wa | Difference in chi-square | Difference with AIC | Difference with BIC |
| --- | --- | --- | --- | --- | --- |
| DES-Dovekie | −0.82 | −0.64 | −10.78 | −6.78 | +4.25 |
| Pantheon+ | −0.85 | −0.52 | −7.56 | −3.56 | +7.20 |
| Union3 | −0.69 | −0.99 | −13.78 | −9.78 | −6.50 |
| None | −0.45 | −1.64 | −8.01 | −4.01 | −2.46 |

The curve fits better than the field in every case, even with the AIC penalty. This suggests that, if dark energy really changes, the exponential slope may not be the right shape.

Matter as a percentage of all energy, and *H*₀ in km/s per megaparsec:

| Supernovae used | Constant: matter | Constant: H₀ | Field: matter | Field: H₀ | Curve: matter | Curve: H₀ |
| --- | --- | --- | --- | --- | --- | --- |
| DES-Dovekie | 30.2 | 68.2 | 30.9 | 67.3 | 31.3 | 67.3 |
| Pantheon+ | 30.2 | 68.2 | 30.8 | 67.4 | 31.1 | 67.5 |
| Union3 | 30.2 | 68.3 | 31.3 | 66.8 | 32.7 | 66.0 |
| None | 30.1 | 68.4 | 30.1 | 68.4 | 35.1 | 63.7 |

## 6. What would kill the model, and what it does not solve

**The prediction that can kill it.** The field never has *w* below −1. The flexible w0–wa curve, fitted to the same data, crosses −1 near *z* = 0.4 and stays below it in the past. If future data confirm that crossing, the model is dead, whatever the value of λ.

**What it does not solve:**

- **The amount of dark energy.** *V*₀ is adjusted to the data, not derived. The old cosmological constant problem is still there.
- **The lightness of the field.** To roll this slowly, the associated particle would have a mass around 10⁻³³ electron-volts. Nothing in known physics explains such a small number.
- **The isolation of the field.** If it interacted noticeably with ordinary matter, it would create an extra force that we do not observe. The model assumes it does not interact.

**Limits of this test:**

- **The idea is not new.** Akrami, Alestas and Nesseris [5] tested the same exponential slope with DESI DR2 and the older DESY5 supernovae. They found λ = 0.70 and a preference of about 3.5 sigma for a non-zero value.
- **The catalog changes the answer.** With DESY5, this program finds an improvement of 8.96, about 3 sigma. With the recalibrated DES-Dovekie version of that catalog, it falls to 3.92, about 2 sigma. The signal therefore depends on how the supernovae are calibrated.
- **Only the expansion is used.** The growth of galaxies and the full map of the primordial light were left out.
- **The field starts at rest.** This is the usual assumption for fields of this kind, but it is an assumption.
- **There is a newer revision of Union3.** Union3.1, already used in [recent work](https://arxiv.org/abs/2610.16496), was not tested here.

## 7. The program

The results above were produced by [`dark_energy.py`](dark_energy.py). The [README](README.md) explains how to run it.

A computer is needed for two reasons. The equation of the field has no ready-made solution when matter and dark energy are both present, so it is solved in hundreds of small steps. And that calculation is repeated more than 20,000 times for each data set, once for each combination of values tested.

The program does not measure or invent data. The first time it runs, it downloads eight public files, about 40 MB in total. The primordial light needs no file: it is three numbers and their uncertainties, copied from the DESI paper [1] into the program.

## 8. Conclusion

**Dark energy may be weakening, but the evidence is not yet enough to say so.** The standard explanation, that it never changes, still stands.

### The answer in one picture

If dark energy is constant, its strength stays on the green line forever. The data prefer, by a little, the blue line, which goes down slowly. On it, dark energy today would have 90.5% of the strength it had at the beginning.

![Strength of dark energy over time: constant at 100%, or falling to 90.5% today according to the best fit](figures/weakening.png)

The blue haze shows the other possible paths. It almost touches the green line, and that is why the study cannot discard the idea that nothing changes. The right side is a projection: it shows what would happen if the model were right, not something that was measured.

### The standard explanation on trial

Think of a courtroom. The standard explanation is the defendant, accused of being wrong.

- **The witnesses for the prosecution** are the three supernova catalogs. They all point in the same direction, but none of them firmly. And they are not independent, because some of the supernovae appear in more than one catalog.
- **The witness for the defense** is the galaxies and the primordial light. Heard alone, they saw no sign of this field.
- **The verdict** is not guilty, for lack of evidence. That is not the same as innocent: the case remains open, and new evidence may change the result.

### What the calculations answered

| Question | Answer in plain words |
| --- | --- |
| Is dark energy weakening? | Maybe. There is a clue, but it is weak. |
| How much would it have lost so far? | About 10% of its strength. The margin of error goes from less than 1% to 18%. |
| Could it be a coincidence? | Yes. Chance alone produces a clue like this 1 time in 30. |
| Is this model the best explanation? | No. The flexible curve, which changes in another way, matches the data better. |
| Has the standard explanation fallen? | No. It is still the simplest one that works. |

### Why it is so hard to decide

The two stories are almost identical. For the distances measured by DESI, the predictions of the two models differ by less than 1%.

Even the future hardly separates them. In 10 billion years, distances between very distant galaxies would be 1.89 times today's with constant dark energy, and 1.83 times in this model. In both cases, the universe grows forever.

### What would settle the question

It will take more precise measurements of galaxies and better calibrated supernovae. If the signal is real, it should grow with the new data. If it is chance, it should vanish.

**To tell someone in one minute:** the universe is growing faster and faster because of something nobody understands. This study tested whether that something is losing strength. The data answered "maybe": there is a clue, but it is too weak to be proof.

## References

1. DESI Collaboration (2025). *DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints*. Physical Review D 112, 083515. [arXiv:2503.14738](https://arxiv.org/abs/2503.14738)
2. Popovic, B., Shah, P., Kenworthy, W. D. et al. (2025). *The Dark Energy Survey Supernova Program: A Reanalysis Of Cosmology Results And Evidence For Evolving Dark Energy With An Updated Type Ia Supernova Calibration*. [arXiv:2511.07517](https://arxiv.org/abs/2511.07517)
3. Brout, D., Scolnic, D., Popovic, B. et al. (2022). *The Pantheon+ Analysis: Cosmological Constraints*. The Astrophysical Journal 938, 110. [arXiv:2202.04077](https://arxiv.org/abs/2202.04077)
4. Rubin, D., Aldering, G., Betoule, M. et al. (2023). *Union Through UNITY: Cosmology with 2,000 SNe Using a Unified Bayesian Framework*. [arXiv:2311.12098](https://arxiv.org/abs/2311.12098)
5. Akrami, Y., Alestas, G., Nesseris, S. (2025). *Has DESI detected exponential quintessence?* [arXiv:2504.04226](https://arxiv.org/abs/2504.04226)
6. Scherrer, R. J., Sen, A. A. (2008). *Thawing quintessence with a nearly flat potential*. Physical Review D 77, 083515. [arXiv:0712.3450](https://arxiv.org/abs/0712.3450)
