#!/usr/bin/env python3
"""
mini_xpp_parser.py - load and simulate ODEs from a simple XPPAUT-style .ode file.

Usage:
    python mini_xpp_parser.py --ode_file model.ode --tmax 10
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
import re
import argparse

# ------------------ Parser ------------------
def parse_ode_file(path):
    with open(path) as f:
        lines = [l.strip() for l in f if l.strip() and not l.strip().startswith("#")]

    eqs = {}
    params = {}
    y0 = {}
    variables = []

    for line in lines:
        # param
        if line.lower().startswith("param"):
            _, rest = line.split(None, 1)
            for token in rest.split(","):
                name, val = token.split("=")
                params[name.strip()] = float(val.strip())

        # init
        elif line.lower().startswith("init"):
            _, rest = line.split(None, 1)
            for token in rest.split(","):
                name, val = token.split("=")
                y0[name.strip()] = float(val.strip())

        # derivative
        elif "/dt" in line:
            m = re.match(r"d(\w+)/dt\s*=\s*(.*)", line)
            if not m:
                raise ValueError(f"Cannot parse equation line: {line}")
            var = m.group(1)
            expr = m.group(2)
            eqs[var] = expr
            if var not in variables:
                variables.append(var)

    return eqs, params, y0, variables

# ------------------ Build RHS ------------------
def make_rhs(eqs, params, variables):
    def rhs(t, y):
        local_vars = {var: y[i] for i, var in enumerate(variables)}
        local_vars.update(params)
        dydt = []
        for var in variables:
            expr = eqs[var]
            dydt.append(eval(expr, {}, local_vars))
        return dydt
    return rhs

# ------------------ MAIN ------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ode_file", required=True, help="Path to .ode file")
    parser.add_argument("--tmax", type=float, default=10.0)
    args = parser.parse_args()

    # Parse ODE file
    eqs, params, y0_dict, variables = parse_ode_file(args.ode_file)

    # ---- Print parsed content first ----
    print("\n===== Parsed ODE File =====")
    print("Equations:")
    for v, expr in eqs.items():
        print(f"  d{v}/dt = {expr}")
    print("\nParameters:")
    for k, v in params.items():
        print(f"  {k} = {v}")
    print("\nInitial Conditions:")
    for v in variables:
        print(f"  {v}(0) = {y0_dict.get(v, 0.0)}")
    print("===========================\n")

    # Build RHS
    rhs = make_rhs(eqs, params, variables)
    y0 = [y0_dict[v] for v in variables]

    # integrate
    t_eval = np.linspace(0, args.tmax, 500)
    sol = solve_ivp(rhs, (0, args.tmax), y0, t_eval=t_eval)

    # plot time series
    plt.figure()
    for i, var in enumerate(variables):
        plt.plot(sol.t, sol.y[i], label=var)
    plt.xlabel("t")
    plt.ylabel("variables")
    plt.legend()
    plt.title(f"Simulation from {args.ode_file}")
    plt.show()

if __name__ == "__main__":
    main()
