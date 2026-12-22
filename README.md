# Pointframe 3D

Interactive rigid registration for robotic perception. Align a moving scan to a reference frame, inspect every matrix, and measure when an apparent match is wrong. The solver and visualization use plain JavaScript with no dependencies.

## Quick start

Download and extract this repository, then open **index.html** in a modern browser. For background benchmark execution serve the folder with **python -m http.server 8000** and visit http://localhost:8000. Local file mode yields between trials but large trials can briefly block input.

Run **node test.js** for correctness checks and **node benchmark.js** for the 20 deterministic trials. Node 20+ is recommended. The CLI prints method index, steps, fit RMSE, true RMSE, rotation error, translation error, milliseconds and termination status.

1. Select **Matches** and press **Step**. Each line connects a source sample to its assigned target. Switch to Before / After to compare both poses with the same camera.
2. Drag to orbit, shift-drag to pan and scroll to zoom. Fit view recenters the scene. Use the Pose selector to perturb either scan about its own centroid. Rotations apply in X, Y, Z order.
3. Open **Math lab**. Compare the matched centroids with the means of the full scans. Toggle principal axes and normals to compare global and local eigenvectors.
4. Select **Benchmarks** and run the suite. Hover a curve for per-step error. Click a row to isolate its method and click again to restore all curves. Each stress case replaces one parameter group relative to your current settings.
5. Import a target to simulate a scan, or supply both files. When using known pairs with independent scans, confirm that corresponding rows match and use equal-length inputs. Export registered, original or target vertices. All processing stays local.

## Derivation

For corresponding column vectors in metres the rigid objective is

$$\min_{R,t}\sum_i \|Rp_i+t-q_i\|^2,\quad R^TR=I,\quad \det R=1.$$

Differentiating with respect to translation gives $t=\bar q-R\bar p$. Let $x_i=p_i-\bar p$ and $y_i=q_i-\bar q$. Orthogonality keeps squared lengths fixed, so expanding the residual leaves only the cross term. Minimize the residual by maximizing $\mathrm{tr}(RH)$ with

$$H=\frac{1}{n}\sum_i x_i y_i^T=U\Sigma V^T.$$

Jacobi plane rotations diagonalize $H^TH$. Its eigenvectors give the columns of V. Compute $\sigma_i=\|Hv_i\|$ and normalize to get the corresponding left singular vectors. Gram–Schmidt completes missing directions. In singular coordinates the maximum trace aligns the strongest directions first. If the unconstrained solution reflects the cloud, reverse the weakest axis.

$$R=V\,\mathrm{diag}(1,1,\det(VU^T))U^T,\qquad
T=\begin{bmatrix}R&t\\0&1\end{bmatrix}.$$

Known-pair SVD uses the original sample indices and ignores injected outliers. Point-to-point ICP finds exact nearest neighbors in a balanced k-d tree, gates by Euclidean distance and repeats Kabsch. Corrections compose on the left. Robust ICP additionally keeps the closest 85% and rejects distances above 2.5 times the median, retaining at least three candidates before the median test.

### Point-to-plane ICP

The least-variance eigenvector of the covariance of 16 neighboring target samples estimates the surface normal. Its sign cancels in the squared objective. Linearize motion about the matched source centroid c. The scalar triple product gives a row of the six-column system

$$A_i=[((p_i-c)\times n_i)^T\quad n_i^T],\qquad b_i=n_i^T(q_i-p_i).$$

Solve for angular and linear increments by diagonalizing the normal equations. Drop eigenvalues below a relative threshold of 1e-8 and damp retained modes by 1e-9 times the largest eigenvalue. Rodrigues rotation applies the angular increment capped at 0.35 rad. Flat surfaces leave tangential motion unobservable. The cross-covariance SVD here is diagnostic.

## Reference results

One Node 24 run, seed 17, 1,200 aircraft points, angles [6, −5, 10] degrees, shift [0.12, −0.08, 0.06] m, 3 mm Gaussian noise per coordinate, 2% outliers, 95% retained source, 0.4 m gate. Stop after 60 steps or absolute change in matched Euclidean RMSE below 1e-6 m. Runtime includes indexing and lazy normals and varies by machine.

| Method | Steps | Fit RMSE (mm) | True RMSE (mm) | Rotation (°) | Translation (mm) | ms |
|---|---:|---:|---:|---:|---:|---:|
| Known pairs | 1 | 5.21 | 5.21 | 0.0166 | 0.15 | 10.3 |
| Point-to-point | 12 | 13.14 | 5.27 | 0.0623 | 0.26 | 38.5 |
| Point-to-plane | 9 | 13.18 | 5.26 | 0.0329 | 0.69 | 119.0 |
| Robust | 25 | 4.43 | 5.22 | 0.0373 | 0.20 | 53.0 |

Fit RMSE uses each method's active matches. True RMSE uses all retained synthetic inliers against their actual target partners, including noise. Compare the latter across methods. Rotation error uses the angle of the relative rotation from its trace. Translation error is the norm of the offset difference. Ground truth is unavailable for independent imports.

| Rotation error (°) | Noise 40 mm | Outliers 30% | Overlap 55% | Initial Z 40° |
|---|---:|---:|---:|---:|
| Known pairs | 0.222 | 0.017 | 0.020 | 0.017 |
| Point-to-point | 0.211 | 0.279 | 0.221 | 0.070 |
| Point-to-plane | 0.073 | 0.242 | 0.969 | 0.126 |
| Robust | 0.351 | 0.035 | 0.046 | 0.037 |

These are single-seed experiments. The oracle has privileged correspondence information. Robust trimming helped with outliers but discarded useful data under high noise.

## Architecture and limitations

- **math.js** implements matrix algebra, Jacobi eigenanalysis, SVD, rigid fitting and spectral least squares.
- **registration.js** handles seeded sampling, spatial queries, correspondence filtering, iterative state and metrics. Overlap crops the source along its original X axis. On independent imports this controls retention, not measured shared surface area.
- **view.js** projects 3D points orthographically with depth sorting and draws charts. Lines and normals are subsampled for clarity.
- **app.js**, **index.html** and **style.css** handle the interactive controls and simulation clock. **benchmark.js** runs as a worker, browser fallback helper or CLI.
- **files.js** reads ASCII XYZ, scalar-field PCD, vertex-first PLY, OBJ and STL vertices. Export writes XYZ coordinates only. Binary files, mesh faces and attributes are excluded. Inputs are sampled in row order to the selected count, capped at 6,000 before outlier injection.
- **test.js** covers geometry, degeneracy, spatial queries, pose recovery and file conversions.

ICP is local. Repeated shapes, severe cropping and large initial errors can give a stable but incorrect solution. Rank below two stops rigid fitting. Forming normal equations squares conditioning, so use metre-scale data near the origin. This laboratory estimates a single rigid pose, without global feature matching, mapping or sensor calibration.
