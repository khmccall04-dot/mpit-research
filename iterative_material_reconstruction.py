"""Experimental nonnegative material reconstruction for archived optical observations."""

import numpy as np
from scipy.sparse import coo_matrix


def parallel_projector(detectors, angles_deg):
    """Sparse pixel-driven parallel-beam splat with the transpose as its exact adjoint."""
    y, x = np.indices((detectors, detectors)) - detectors//2
    active = np.flatnonzero(x*x + y*y <= (detectors/2 - .5)**2)
    theta = np.deg2rad(angles_deg)
    rays = x.flat[active]*np.cos(theta[:, None]) - y.flat[active]*np.sin(theta[:, None]) + detectors//2
    lower = np.floor(rays).astype(int)
    fraction = rays - lower
    views = len(theta)
    rows = np.concatenate((lower*views + np.arange(views)[:, None], (lower+1)*views + np.arange(views)[:, None])).ravel()
    columns = np.tile(active, 2*views)
    weights = np.concatenate((1-fraction, fraction)).ravel()
    valid = (rows >= 0) & (rows < detectors*views) & (weights > 0)
    return coo_matrix((weights[valid], (rows[valid], columns[valid])),
                      shape=(detectors*views, detectors**2)).tocsr()


def reference_precision(sample, flat, valid, weights, read_noise):
    """Apply an approximate log-count precision with reused-flat covariance retained."""
    sample_positive = np.maximum(sample, 1)
    flat_positive = np.maximum(flat, 1)
    flat_prediction = np.einsum('bdf,bvf->bdv', flat_positive, weights)
    diagonal = np.where(valid, sample_positive**2/(sample_positive + read_noise**2), 0)
    # In each detector bin, Cov(log(sample/flat)) = diag(v_sample) + U U^T.
    u = (weights[:, None] * np.sqrt(flat_positive[:, :, None, :] + read_noise**2)
         / flat_prediction[:, :, :, None])
    du = diagonal[..., None]*u
    correction = np.linalg.solve(np.eye(flat.shape[-1]) + np.swapaxes(u, -1, -2) @ du,
                                 np.swapaxes(du, -1, -2))
    scale = np.mean((diagonal - np.einsum('bdvf,bdfv->bdv', du, correction))[valid])
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError('reference precision has no positive observed support')

    def apply(residual):
        shaped = residual.reshape(sample.shape)
        adjustment = (du @ (correction @ shaped[..., None]))[..., 0]
        return ((diagonal*shaped - adjustment) / scale).reshape(residual.shape)

    return apply


def _smoothness(image):
    difference_x = np.diff(image, axis=2)
    difference_y = np.diff(image, axis=1)
    gradient = np.zeros_like(image)
    gradient[:, :, :-1] -= difference_x
    gradient[:, :, 1:] += difference_x
    gradient[:, :-1] -= difference_y
    gradient[:, 1:] += difference_y
    return gradient, np.sum(difference_x**2) + np.sum(difference_y**2)


def reconstruct_iterative(attenuation, valid, coefficients, projector, *, penalty, iterations, precision=None):
    """Projected FISTA on the joint spectral and spatial model, with masked-ray support."""
    bands, detectors, views = attenuation.shape
    if valid.shape != attenuation.shape or not np.all(np.any(valid, axis=(1, 2))):
        raise ValueError('every band must have observed rays')
    if (not np.isfinite(attenuation[valid]).all() or coefficients.shape != (bands, 2)
            or not np.isfinite(coefficients).all() or penalty < 0 or not np.isfinite(penalty) or iterations < 1):
        raise ValueError('invalid iterative reconstruction inputs')
    use = valid.reshape(bands, -1)
    observed = np.where(valid, attenuation, 0).reshape(bands, -1)
    apply_precision = (lambda residual: np.where(use, residual, 0)) if precision is None else precision
    adjoint = projector.T.tocsr()

    def objective(image, target, gradient=False):
        projected = coefficients @ (projector @ image.T).T
        residual = projected - target
        weighted = apply_precision(residual)
        smooth_gradient, smooth_energy = _smoothness(image.reshape(2, detectors, detectors))
        loss = .5*(np.sum(residual*weighted) + penalty*smooth_energy)
        if gradient:
            back = (adjoint @ (coefficients.T @ weighted).T).T
            return loss, back + penalty*smooth_gradient.reshape(image.shape)
        return loss

    vector = np.random.default_rng(12345).standard_normal((2, detectors**2))
    for _ in range(18):
        vector /= np.linalg.norm(vector)
        _, vector = objective(vector, 0, gradient=True)
    lipschitz = max(1e-10, 1.05*np.linalg.norm(vector))
    image = np.zeros((2, detectors**2))
    extrapolated = image.copy()
    momentum = 1.0
    for _ in range(iterations):
        previous, grad = objective(extrapolated, observed, gradient=True)
        for _ in range(25):
            candidate = np.maximum(extrapolated - grad/lipschitz, 0)
            change = candidate - extrapolated
            value = objective(candidate, observed)
            if value <= previous + np.sum(grad*change) + .5*lipschitz*np.sum(change**2) + 1e-12:
                break
            lipschitz *= 2
        else:
            raise RuntimeError('iterative reconstruction failed its objective bound')
        updated = .5*(1 + np.sqrt(1 + 4*momentum**2))
        if np.sum((extrapolated-candidate)*(candidate-image)) > 0:
            updated = 1.0
        extrapolated = candidate + ((momentum-1)/updated)*(candidate-image) if updated > 1 else candidate
        image, momentum = candidate, updated
    return image.reshape(2, detectors, detectors)
