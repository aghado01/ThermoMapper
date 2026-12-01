Wenhan Zhou

  • 3rd+

Researcher | ML, Optimization & Uncertainty Quantification

5h • 


Follow


How can forecasting models adapt to distributional shifts?


With a simple moving average, we have to choose a window size:
1. A short window adapts quickly but is sensitive to noise.
2. A long window reduces noise but adapts slowly to regime changes.

What if we could find the optimal balance that adjusted itself as new data arrives?

Bayesian Online Changepoint Detection (BOCPD) offers a way to update how much weight to assign to historical windows through data. That makes it more adaptable to different shifts than a moving average with a fixed window size.

What makes this interesting is that, under conjugate modeling assumptions, we obtain an analytically tractable posterior predictive distribution. So uncertainty quantification under distribution shifts emerges naturally from the inference itself!

With such properties, BOCPD become especially valuable in applications like demand forecasting and energy markets, where historical patterns can suddenly change unpredictably.