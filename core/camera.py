from dataclasses import dataclass
import numpy as np

@dataclass
class Camera:
    focal: np.float64
    focal_std: np.float64
    center: np.ndarray
    center_std: np.ndarray
    radial_dist: np.ndarray
    radial_dist_std: np.ndarray
    sample_size: np.float64
    shape: tuple[int, int]

    def to_photogrammetric(self, xy: tuple[float, float], std: float) -> tuple[np.ndarray, np.ndarray]:
        # sensor in pixels
        var = np.diag([std**2]*2)
        coords = np.array([xy[0] - self.shape[0]/2, self.shape[1]/2 - xy[1]])

        # sensor in mm
        var[:] *= self.sample_size**2
        coords[:] *= self.sample_size

        # distorted photogrammetric
        var[:] += np.diag(self.center_std**2)
        coords[:] -= self.center

        # undistorted photogrammetric
        sigma_x = np.zeros((5, 5))
        sigma_x[:2, :2] = var
        sigma_x[2:, 2:] = np.diag(self.radial_dist_std**2)
        coords2 = coords**2
        r2 = coords2.sum()
        r_vec = np.array([1, r2, r2**2])
        dk = 2*self.radial_dist[1] + 4*self.radial_dist[2]*r2
        dk_vec = self.radial_dist @ r_vec
        xydk = -coords[0]*coords[1]*dk
        g = np.array([
            [1 - coords2[0]*dk - dk_vec, xydk, *(-coords[0]*r_vec)],
            [xydk, 1 - coords2[1]*dk - dk_vec, *(-coords[1]*r_vec)]
        ])
        var[:] = g @ sigma_x @ g.T
        coords[:] -= coords*dk_vec

        return coords, var
