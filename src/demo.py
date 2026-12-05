"""Small, data-free example of a centred-window intervention (not VideoPose3D)."""

W = (0.15, -0.35, 0.8, 0.35, 0.15)

def lift(window):
    if len(window) != len(W):
        raise ValueError("Expected a five-frame window.")
    z = sum(w * x for w, x in zip(W, window))
    return z + 0.7 * z * z + 0.25 * z**3

def response(window, residual):
    """Finite displacement, tangent at reference and two-endpoint approximation."""
    if len(window) != len(W) or len(residual) != len(W):
        raise ValueError("Window and residual must both contain five values.")
    tip = [x + e for x, e in zip(window, residual)]
    z = sum(w * x for w, x in zip(W, window))
    dz = sum(w * e for w, e in zip(W, residual))
    def jv(a):
        return (1 + 1.4 * a + 0.75 * a * a) * dz
    return lift(tip) - lift(window), jv(z), (jv(z) + jv(z + dz)) / 2

def clean_neighbours(amplitude=2.0):
    reference = [0.0] * 9
    centre = 4
    out = {}
    for output in range(2, 7):
        event_in_window = centre - (output - 2)
        delta = [0.0] * 5
        delta[event_in_window] = amplitude
        out[output-centre] = response(reference[output-2:output+3], delta)
    return out

def main():
    print("Synthetic 1D example only; not an experiment or a VideoPose3D run.")
    print("relative frame  finite change   one tangent   two-endpoint")
    for i, vals in clean_neighbours().items():
        print(f"{i:+d}       " + "   ".join(f"{v:12.5f}" for v in vals))

if __name__ == "__main__":
    main()
