# 🧠 Computational Neuroscience Mini-Projects (BCS304)

This repository contains a series of mini-projects developed as part of the *Theoretical Neuroscience* course at KAIST. The goal is to understand the computational principles behind neural systems — from single-neuron dynamics to decision-making — using mathematical modeling, simulation, and data analysis.

---

## 🧩 Project Topics

Each project focuses on a key concept in computational neuroscience:

- 🔌 **Neuron Modeling**  
  Izhikevich, Leaky Integrate-and-Fire (LIF), and Hodgkin–Huxley models.

- 📊 **Neural Coding & Information Theory**  
  Poisson spike trains, entropy, Fano factor, spike pattern statistics.

- 🔁 **Synaptic Plasticity**  
  Spike-Timing-Dependent Plasticity (STDP) and learning rules.

- 🌐 **Neural Network Dynamics**  
  Coupled neurons, noise effects, synchronization.

- 👁️ **Receptive Fields**  
  Gabor filters and reverse correlation for visual stimuli.

- 🧮 **Decision Making**  
  Signal detection theory, ROC curves, accumulation models.

---

## 📂 Project Structure

Each folder contains MATLAB code and a report summarizing the methodology and results.

<details>
<summary><strong>Click to view folder breakdown</strong></summary>

| Folder              | Description                                                                 |
|---------------------|-----------------------------------------------------------------------------|
| `project1/`         | LIF neuron: firing rate, response to input, effects of noise                |
| `project2/`         | Hodgkin–Huxley model, spike detection, coupled neuron analysis              |
| `project3/`         | Stimulus-response, ROC curve, decision-making models                        |
| `project4/`         | Entropy of spike trains, Poisson vs exponential coding                      |
| `midterm_project/`  | Poisson processes, Fano factor, Gabor receptive field estimation            |
| `Final_project/`    | Izhikevich neuron, STDP learning, spike pattern clustering, perceptron      |

</details>

---


## Browse the projects

| Project | Code and reports |
| --- | --- |
| LIF neuron dynamics | [Project 1](comp_neuro_projects/project1/) |
| Hodgkin–Huxley and coupled neurons | [Project 2](comp_neuro_projects/project2/) |
| Decision-making and signal detection | [Project 3](comp_neuro_projects/project3/) |
| Neural entropy and spike statistics | [Project 4](comp_neuro_projects/project4/) |
| Poisson spiking and receptive fields | [Midterm](comp_neuro_projects/midterm_project/) |
| Izhikevich dynamics and learning | [Final](comp_neuro_projects/Final_project/) |

## Reproducing the simulations

Clone the repository, open the selected subfolder under `comp_neuro_projects/`, and consult its report before running the MATLAB scripts. Run scripts from their own project directory so relative data paths resolve. The reports document model equations, parameters, figures and interpretation; they are the starting point for reproducing the results.

MATLAB is required. Toolbox and version requirements are not yet fully documented, and the simulations have not been independently rerun for this README update. These are course-based modeling exercises, not a claim of novel research.

Related: [mathematical modeling and biological data analysis](https://github.com/EliasSf73/Mathematical-modeling-project).
