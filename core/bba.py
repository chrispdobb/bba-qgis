from dataclasses import dataclass
import numpy as np
from itertools import combinations
from .camera import Camera
from .mult import vecdot, matvec

class ConvergenceError(BaseException):
    "Adjustment did not converge."
    def __init__(self, *args: object) -> None:
        super().__init__(*args)

photo_t = np.dtype([
    ("name", '16S'),
    ("xyz", 'f8', 3),
    ("opk", 'f8', 3),
    ("var", 'f8', (6,6)),
])
gpt_t = np.dtype([
    ("name", '16S'),
    ("xyz", 'f8', 3),
    ("var", 'f8', (3,3)),
    ("obs", '?', 3)
])
ppt_t = np.dtype([
    ("gpt", int),
    ("photo", int),
    ("xy", 'f8', 2),
    ("var", 'f8', (2,2))
])

@dataclass
class Model:
    photos: np.ndarray # photo name and EOP
    gpts: np.ndarray # ground point name and coordinates
    ppts: np.ndarray # photo point coordinates and pointers
    camera: Camera

    @classmethod
    def new(cls,
        photo_dict: dict[str, dict[str, tuple[float, float]]],
        gcp_dict: dict[str, tuple[float|None, float|None, float|None]],
        ground_std: float,
        photo_std: float,
        camera: Camera
    ):
        photo_rec = np.empty((), photo_t)
        gpt_rec = np.empty((), gpt_t)
        ppt_rec = np.empty((), ppt_t)

        photos_list: list[np.ndarray] = []
        gpts_list: list[np.ndarray] = []
        ppts_list: list[np.ndarray] = []

        gpt_idxs: dict[str, int] = {}
        gpt_count = 0

        # read ground points
        gpt_rec["var"] = np.diag([ground_std**2]*3)
        for (gcp_name, xyz) in gcp_dict.items():
            gpt_rec["name"] = str.encode(gcp_name)
            for axis in range(3):
                if isinstance(xyz[axis], float):
                    gpt_rec["obs"][axis] = True
                    gpt_rec["xyz"][axis] = xyz[axis]
                else:
                    gpt_rec["obs"][axis] = False
                    gpt_rec["xyz"][axis] = np.nan
            gpts_list.append(gpt_rec.copy())
            gpt_idxs[gcp_name] = gpt_count
            gpt_count += 1

        # read photo observations
        photo_rec["xyz"][:] = np.nan
        photo_rec["opk"][:] = np.nan
        photo_rec["var"][:] = np.nan

        gpt_rec["xyz"][:] = np.nan
        gpt_rec["var"][:] = np.nan
        gpt_rec["obs"][:] = False

        for (photo_idx, (photo_name, in_photo)) in enumerate(photo_dict.items()):
            photo_rec["name"] = str.encode(photo_name)
            photos_list.append(photo_rec.copy())
            ppt_rec["photo"] = photo_idx
            for (gpt_name, xy) in in_photo.items():
                gpt_idx = gpt_idxs.get(gpt_name)
                if gpt_idx == None:
                    gpt_rec["name"] = str.encode(gpt_name)
                    gpts_list.append(gpt_rec.copy())
                    gpt_idxs[gpt_name] = gpt_count
                    gpt_idx = gpt_count
                    gpt_count += 1
                coord, var = camera.to_photogrammetric(xy, photo_std)
                ppt_rec["gpt"] = gpt_idx
                ppt_rec["xy"][:] = coord
                ppt_rec["var"][:] = var
                ppts_list.append(ppt_rec.copy())

        return Model(np.array(photos_list), np.array(gpts_list), np.array(ppts_list), camera)

    def footprint(self) -> dict[str, list[tuple[float, float, float]]]:
        out: dict[str, list[tuple[float, float, float]]] = {}
        corners: list[tuple[float, float, float]] = []
        z_mean = (self.gpts["xyz"][:,2].max() + self.gpts["xyz"][:,2].min())/2
        r = self.__get_rot()[0]
        for (i, photo_rec) in enumerate(self.photos):
            for cl in [
                (self.camera.shape[0], self.camera.shape[1]),
                (0, self.camera.shape[1]),
                (0, 0),
                (self.camera.shape[0], 0)
            ]:
                xy = self.camera.to_photogrammetric(cl, 0.0)[0]
                corners.append((*(
                    photo_rec["xyz"][:2] + (z_mean - photo_rec["xyz"][2])
                    *(r[i,:,:2].T @ [*xy, -self.camera.focal])
                    /(r[i,:,2] @ [*xy, -self.camera.focal])
                ), z_mean))
            out[bytes.decode(photo_rec["name"], "utf-8")] = corners.copy()
            corners.clear()
        return out

    def __estimate_eop(self):
        a: list[np.ndarray] = []
        b: list[float] = []
        a_rec = np.zeros(self.photos.size*4)

        for axis in range(2):
            eq = ( #                 x  y           p1                         p2
                lambda xy: np.array([1, 0,-xy[1]/self.camera.focal, xy[0]/self.camera.focal], float),
                lambda xy: np.array([0, 1, xy[0]/self.camera.focal, xy[1]/self.camera.focal], float)
            )[axis]
            for gpt_idx in range(self.gpts.size):
                # 0 = eq1 - eq2
                for ppt_recs in combinations(self.ppts[self.ppts["gpt"] == gpt_idx], 2):
                    for (sign, ppt_rec) in zip((1, -1), ppt_recs):
                        a_rec[4*ppt_rec["photo"]:4*ppt_rec["photo"]+4] = sign*eq(ppt_rec["xy"])
                    a.append(a_rec.copy())
                    b.append(0)
                    a_rec[:] = 0
                # axis = eq
                if self.gpts[gpt_idx]["obs"][axis]:
                    for ppt_rec in self.ppts[self.ppts["gpt"] == gpt_idx]:
                        a_rec[ppt_rec["photo"]*4:ppt_rec["photo"]*4+4] = eq(ppt_rec["xy"])
                        a.append(a_rec.copy())
                        b.append(self.gpts[gpt_idx]["xyz"][axis])
                        a_rec[ppt_rec["photo"]*4:ppt_rec["photo"]*4+4] = 0

        params = np.linalg.lstsq(np.array(a), np.array(b), rcond=None)[0]
        del a, b

        # attribute estimated EOPs
        x: float; y: float; p1: float; p2: float
        for photo_idx in range(self.photos.size):
            in_photo = self.gpts[self.ppts[self.ppts["photo"] == photo_idx]["gpt"]]
            x, y, p1, p2 = params[photo_idx*4:photo_idx*4+4]
            self.photos[photo_idx]["xyz"][:] = [
                x, y, in_photo[in_photo["obs"][:, 2]]["xyz"][:, 2].mean() + np.sqrt(p1**2 + p2**2)
            ]
            self.photos[photo_idx]["opk"][:] = [0, 0, np.arctan2(p1, p2)]

    def __estimate_tie(self):
        def get_coef(xy: np.ndarray, kappa: float) -> np.ndarray:
            sk = np.sin(kappa)
            ck = np.cos(kappa)
            return np.array([
                [1, 0, (xy[0]*ck - xy[1]*sk)/self.camera.focal],
                [0, 1, (xy[0]*sk + xy[1]*ck)/self.camera.focal]
            ])

        coef = np.empty((2,3))
        ppt_mask = np.empty(self.ppts.size, '?')

        for gpt_idx in np.where(~np.all(self.gpts["obs"], 1))[0]:
            gpt_rec = self.gpts[gpt_idx]
            ppt_mask[:] = (self.ppts["gpt"] == gpt_idx)
            b = np.empty(ppt_mask.sum()*2)
            a = np.empty((b.shape[0], 3-gpt_rec["obs"].sum()))
            for (i, ppt_rec) in enumerate(self.ppts[ppt_mask]):
                photo_rec = self.photos[ppt_rec["photo"]]
                coef[:] = get_coef(ppt_rec["xy"], photo_rec["opk"][2])
                a[i*2:i*2+2] = coef[:, ~gpt_rec["obs"]]
                b[i*2:i*2+2] = coef @ photo_rec["xyz"] - coef[:, gpt_rec["obs"]] @ gpt_rec["xyz"][gpt_rec["obs"]]
            gpt_rec["xyz"][~gpt_rec["obs"]] = np.linalg.lstsq(a, b, rcond=None)[0]

    def __get_rot(self) -> np.ndarray:
        so, sp, sk = np.sin(self.photos["opk"].T)
        co, cp, ck = np.cos(self.photos["opk"].T)
        z = np.zeros(self.photos.size)

        return np.array([
            [ # R
                [ cp*ck,co*sk+so*sp*ck,so*sk-co*sp*ck],
                [-cp*sk,co*ck-so*sp*sk,so*ck+co*sp*sk],
                [ sp,        -so*cp,         co*cp   ]
            ],
            [ # dR/do
                [z,-so*sk+co*sp*ck,co*sk+so*sp*ck],
                [z,-so*ck-co*sp*sk,co*ck-so*sp*sk],
                [z,      -co*cp,        -so*cp   ]
            ],
            [ # dR/dp
                [-sp*ck, so*cp*ck,-co*cp*ck],
                [ sp*sk,-so*cp*sk, co*cp*sk],
                [ cp,    so*sp,   -co*sp   ]
            ],
            [ # dR/dk
                [-cp*sk, co*ck-so*sp*sk, so*ck+co*sp*sk],
                [-cp*ck,-co*sk-so*sp*ck,-so*sk+co*sp*ck],
                [     z,              z,              z]
            ]
        ]).transpose((0, 3, 1, 2))

    def adjust(self) -> int:

        def to_mat(array: np.ndarray) -> np.ndarray:
            return np.swapaxes(array, 1, 2).reshape(-1, array.shape[1])

        MAX_ITERATIONS = 100
        # center geographic coordinates
        geo_offset = np.empty(3)
        for axis in range(3):
            values = self.gpts[self.gpts["obs"][:, axis]]["xyz"][:, axis]
            geo_offset[axis] = (values.max() + values.min())/2
            self.gpts["xyz"][:, axis] -= geo_offset[axis]

        # initial parameters
        self.__estimate_eop()
        self.__estimate_tie()

        eq_count = self.ppts.size*2
        known_xyz = np.sum(self.gpts["obs"]).astype(int)
        param_count = self.photos.size*6 + (self.gpts.size*3 - known_xyz)
        obs_count = known_xyz + eq_count

        iter_count = 0
        # intermediary matrices
        rows = np.arange(self.ppts.size, dtype=int)
        obs_col = np.empty(self.gpts["obs"].shape, int)
        obs_col[self.gpts["obs"]] = np.arange(known_xyz, dtype=int)
        par_col = np.empty(self.gpts["obs"].shape, int)
        par_col[~self.gpts["obs"]] = np.arange(self.gpts.size*3 - known_xyz, dtype=int) + self.photos.size*6
        delta = np.empty((self.ppts.size, 3))
        r = np.empty((4, self.ppts.size, 3, 3))
        k = np.empty((self.ppts.size, 1))
        k2 = np.empty((self.ppts.size, 1))
        other = np.empty(2, int)
        dxyz = np.empty((self.ppts.size, 2))
        mask = np.empty(self.ppts.size, '?')
        # adjustment matrices
        w = np.empty(eq_count)
        a = np.zeros((self.ppts.size, param_count, 2))
        b = np.zeros((self.ppts.size, obs_count, 2))
        c = np.empty((eq_count, eq_count))
        p_inv = np.zeros((obs_count, obs_count))
        p_inv[:known_xyz,:known_xyz] = np.eye(known_xyz)
        xc = np.full(param_count, np.inf)
        tolerance = np.concatenate((
            np.full(self.photos.size*3, 0.01),
            np.full(self.photos.size*3, np.deg2rad(1/3600)),
            np.full(self.gpts.size*3 - known_xyz, 0.01)
        ))
        for (i, ppt_rec) in enumerate(self.ppts):
            offset = known_xyz+i*2
            p_inv[offset:offset+2, offset:offset+2] = ppt_rec["var"]
        for i in range(2): b[rows, known_xyz + 2*rows + i, i] = 1.0
        while np.any(np.abs(xc) > tolerance) and (iter_count < MAX_ITERATIONS):
            delta[:] = self.gpts[self.ppts["gpt"]]["xyz"] - self.photos[self.ppts["photo"]]["xyz"]
            r[:] = self.__get_rot()[:, self.ppts["photo"]]
            k2[:, 0] = 1/vecdot(r[0,:,2], delta)
            k[:] = k2*self.camera.focal
            k2[:] *= k
            w[:] = np.ravel(self.ppts["xy"] + k*matvec(r[0,:,:2], delta))
            for axis in range(3):
                other[:] = [axis+1, axis+2]
                other[:] %= 3
                dxyz[:] = k2*(
                    r[0,:,:2,axis]*vecdot(r[0,:,2,other].T, delta[:,other])[:,None]
                    -r[0,:,2,axis,None]*matvec(r[0,:,:2][...,other], delta[:,other])
                )
                # Xs, Ys, Zs
                a[rows, self.ppts["photo"]*3+axis] = -dxyz
                # omega, phi, kappa
                a[rows, self.photos.size*3 + self.ppts["photo"]*3+axis] = (
                    k*matvec(r[axis+1,:,:2], delta)-k2*matvec(r[0,:,:2], delta)*vecdot(r[axis+1,:,2], delta)[:,None]
                )
                mask[:] = self.gpts[self.ppts["gpt"]]["obs"][:, axis]
                # GCP
                b[mask, obs_col[self.ppts[mask]["gpt"], axis]] = dxyz[mask]
                # tie points
                mask[:] = ~mask
                a[mask, par_col[self.ppts[mask]["gpt"], axis]] = dxyz[mask]
            c[:] = np.linalg.cholesky(to_mat(b) @ p_inv @ to_mat(b).T)
            xc[:] = -np.linalg.lstsq(np.linalg.solve(c, to_mat(a)), np.linalg.solve(c, w), rcond=None)[0]
            self.photos["xyz"][:] += xc[:self.photos.size*3].reshape(-1, 3)
            self.photos["opk"][:] += xc[self.photos.size*3:self.photos.size*6].reshape(-1, 3)
            self.gpts["xyz"][~self.gpts["obs"]] += xc[self.photos.size*6:]
            iter_count += 1
        if iter_count == MAX_ITERATIONS: raise ConvergenceError
        # remove geographic offset
        self.gpts["xyz"][:] += geo_offset
        self.photos["xyz"][:] += geo_offset
        # adjustment analysis
        a = to_mat(a)
        b = to_mat(b)
        m_inv = np.linalg.inv(b @ p_inv @ b.T)
        v = -p_inv @ b.T @ m_inv @ (a @ xc + w)
        self.gpts["xyz"][self.gpts["obs"]] += v[:known_xyz]
        self.ppts["xy"][:] += v[known_xyz:].reshape(-1, 2)
        var_post = (v.T @ np.linalg.inv(p_inv) @ v)/(eq_count - param_count)
        sigma_x = var_post * np.linalg.inv(a.T @ m_inv @ a)
        sigma_l = var_post*(
            p_inv+p_inv@b.T@m_inv@a@np.linalg.inv(a.T@ m_inv@a)@a.T@m_inv@b@p_inv-p_inv@b.T@m_inv@b@p_inv
        )
        for i in range(self.photos.size):
            idx = np.r_[3*i:3*i+3, self.photos.size*3 + 3*i:self.photos.size*3 + 3*i+3]
            self.photos["var"][i] = sigma_x[np.ix_(idx, idx)]
        l_offset = 0
        x_offset = 0
        var_mask = np.empty((3, 3), '?')
        for gpt_rec in self.gpts:
            gpt_rec["var"][:] = 0

            n = np.sum(gpt_rec["obs"]).astype(int)
            var_mask[:] = gpt_rec["obs"][None].repeat(3, 0) & gpt_rec["obs"][:,None].repeat(3, 1)
            gpt_rec["var"][var_mask] = sigma_l[l_offset:l_offset+n,l_offset:l_offset+n].flatten()
            l_offset += n

            n = 3 - n
            var_mask[:] = (~gpt_rec["obs"])[None].repeat(3, 0) & (~gpt_rec["obs"])[:,None].repeat(3, 1)
            gpt_rec["var"][var_mask] = sigma_x[x_offset:x_offset+n,x_offset:x_offset+n].flatten()
            x_offset += n
        for (i, ppt_rec) in enumerate(self.ppts):
            ppt_rec["var"][:] = sigma_l[known_xyz+i*2:known_xyz+i*2+2, known_xyz+i*2:known_xyz+i*2+2]
        return iter_count
