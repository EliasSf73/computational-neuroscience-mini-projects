# Computational neuroscience

These MATLAB simulations are from Theoretical Neuroscience at KAIST (BCS304). I studied how neurons respond to input, how spike trains carry information and how synaptic timing affects learning.

| Project | Experiments |
| --- | --- |
| [Leaky integrate-and-fire neurons](leaky-integrate-and-fire/) | Measure firing near threshold and compare the response to constant current and background noise. |
| [Neuron excitability and synaptic coupling](excitability-and-synaptic-coupling/) | Compare Hodgkin-Huxley and integrate-and-fire response curves, then examine synchrony under excitatory and inhibitory coupling. |
| [Spike statistics and visual receptive fields](spike-statistics-and-receptive-fields/) | Estimate the Fano factor, analyze interspike intervals and reconstruct Gabor filters from stimulus responses. |
| [Entropy of spike counts](spike-count-entropy/) | Compare empirical and analytical entropy for Poisson and geometric spike counts. |
| [Signal detection and decision thresholds](signal-detection/) | Vary the decision threshold and measure hit rates, false alarms and ROC curves. |
| [Spiking, plasticity and perceptron learning](spiking-plasticity-and-learning/) | Compare bursting and fast-spiking inputs, plot a spike timing dependent plasticity window and train an AND perceptron. |

## Running the simulations

Open a project directory in MATLAB and set it as the working directory. Start with the report in that directory to match each figure to its parameters. The plots from noisy simulations can vary between runs.

For example, run [the current response simulation](leaky-integrate-and-fire/noisy_fi_curve.m) to compare firing rates with and without background noise. For visual coding, start with [the Gabor filter](spike-statistics-and-receptive-fields/gabor_receptive_field.m) and then try [reverse correlation](spike-statistics-and-receptive-fields/reverse_correlation.m).

The original files include two identical Fano factor scripts, two copies of the spike statistics guide and an empty MATLAB file. The duplicate copies and empty placeholder are labeled accordingly.

[Mathematical modeling of biological systems](https://github.com/EliasSf73/Mathematical-modeling-project)
