# Fault-Tolerant Control on Subsea Injection System

This repository contains simulations for faulted cascade pump on the subsea seawater injeciton system using proposed hierarchical resilient (fault-tolerant) control (HRC) framework (supervisory RTO, stochastic offset-free NMPC, and nonlinear observer), supporting our submission to the SICE Festival 2026 with Annual Conference.

## Purpose

Sharing MATLAB code and data for reproducing results and facilitating review.

## Repository Structure

* **`PumpHRC.m`**: MATLAB simulation code for HRC framework of the cascade pump system.
* **`FeedDist.mat`**: Sequential data to accompany `PumpHRC.m`.

## Requirement

* [Matlab Optimization Toolbox](https://se.mathworks.com/products/optimization.html)
* [YALMIP: A Toolbox for Modeling and Optimization in MATLAB](https://yalmip.github.io)
* [Gurobi Optimization](https://www.gurobi.com)

## Reference

M. Hilmi and M. A. Lundteigen, "Hierarchical Fault-Tolerant Control on Subsea Seawater Injection Systems," 2026 SICE Festival with Annual Conference (SICE FES), Yokohama, Japan, 2026, pp. 832-839, doi: 10.23919/SICEFES71276.2026.11739180.
```
@INPROCEEDINGS{HRC-SDWI,
  author={Hilmi, Muhammad and Lundteigen, Mary Ann},
  booktitle={2026 SICE Festival with Annual Conference (SICE FES)}, 
  title={Hierarchical Fault-Tolerant Control on Subsea Seawater Injection Systems}, 
  year={2026},
  volume={},
  number={},
  pages={832-839},
  doi={10.23919/SICEFES71276.2026.11739180}
}
```
This repository directly supports data and code for our paper submission.
