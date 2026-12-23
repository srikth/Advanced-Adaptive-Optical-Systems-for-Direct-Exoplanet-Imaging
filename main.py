
import numpy as np
import matplotlib.pyplot as plt

rng = np.random.default_rng(11)
N, NACT, WL = 96, 24, 550.0            # pupil pixels, actuators across, nm
PLANET_SEP, PLANET_CONTRAST = 6.0, 1e-8

p = (np.arange(N) - N / 2 + 0.5) / N   # pupil coordinate in diameters
X, Y = np.meshgrid(p, p)
PUPIL = (np.hypot(X, Y) <= 0.5).astype(float)
NORM = PUPIL.sum()


def surface(rms, power=2.5):
    f = np.hypot(*np.meshgrid(np.fft.fftfreq(N), np.fft.fftfreq(N)))
    f[0, 0] = np.inf
    s = np.fft.ifft2((rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N)))
                     * f**(-power / 2)).real
    s -= s[PUPIL > 0].mean()
    return s * rms / s[PUPIL > 0].std()


def coronagraph(field):
    """Ideal coronagraph: removes the perfectly flat on-axis component."""
    return field - PUPIL * (field * PUPIL).sum() / NORM


def mft(field, xi, eta):
    """Focal-plane field at positions xi, eta (units of lambda/D)."""
    ex = np.exp(-2j * np.pi * np.outer(xi, p))
    ey = np.exp(-2j * np.pi * np.outer(eta, p))
    return ey @ field @ ex.T / NORM


PHASE_ERR = surface(10.0)                      # nm RMS
AMP_ERR = surface(0.003)                       # fractional RMS


def star_field(dm_surface):
    phase = 2 * np.pi * (PHASE_ERR + dm_surface) / WL
    return coronagraph(PUPIL * (1 + AMP_ERR) * np.exp(1j * phase))


def main(iterations=12, regularisation=1e-5):
    centres = np.linspace(-0.5, 0.5, NACT)
    pitch = centres[1] - centres[0]
    g = np.exp(-((p[:, None] - centres[None, :]) / (0.75 * pitch))**2)
    acts = [(i, j) for i in range(NACT) for j in range(NACT)
            if np.hypot(centres[i], centres[j]) <= 0.5 + pitch / 2]

    # dark hole: 3-10 lambda/D to one side of the star
    dx, dy = np.arange(3, 10.1, 0.5), np.arange(-7, 7.1, 0.5)

    # Jacobian: effect of 1 nm on each actuator
    jac = np.array([mft(coronagraph(PUPIL * 2j * np.pi / WL
                                    * np.outer(g[:, i], g[:, j])), dx, dy).ravel()
                    for i, j in acts]).T
    a = np.vstack([jac.real, jac.imag])
    ata = a.T @ a
    gain = np.linalg.solve(ata + regularisation * np.diag(ata).max()
                           * np.eye(len(acts)), a.T)

    command = np.zeros((NACT, NACT))
    rows, cols = map(list, zip(*acts))
    history = []
    view = np.arange(-12, 12.1, 0.25)
    planet = (PUPIL * np.sqrt(PLANET_CONTRAST)
              * np.exp(2j * np.pi * PLANET_SEP * X))

    def image(dm):
        total = np.abs(mft(star_field(dm), view, view))**2
        return total + np.abs(mft(coronagraph(planet), view, view))**2

    before = image(np.zeros((N, N)))
    for k in range(iterations + 1):
        dm = g @ command @ g.T
        e = mft(star_field(dm), dx, dy).ravel()
        history.append(np.mean(np.abs(e)**2))
        print(f"iteration {k:2d}: mean dark-hole contrast {history[-1]:.2e}")
        if k < iterations:
            command[rows, cols] -= gain @ np.concatenate([e.real, e.imag])
    after = image(g @ command @ g.T)

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    for axis, img, title in ((ax[0], before, "Before correction"),
                             (ax[1], after, "After EFC (planet at +6 λ/D)")):
        im = axis.imshow(np.log10(img + 1e-12), origin="lower", cmap="inferno",
                         vmin=-10, vmax=-4, extent=[-12, 12, -12, 12])
        axis.set(title=title, xlabel="λ/D")
        fig.colorbar(im, ax=axis, label="log10 contrast")
    ax[2].semilogy(history, "o-")
    ax[2].set(xlabel="Iteration", ylabel="Mean contrast", title="Convergence")
    fig.tight_layout()
    fig.savefig("exoplanet_dark_hole.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
