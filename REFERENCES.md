References and Credits
Background literature for the Kalman filtering tutorial, followed by teaching-material and implementation credits.
General filtering and estimation theory
Kalman, R. E. (1960). A new approach to linear filtering and prediction problems. Journal of Basic Engineering, 82(1), 35–45.  
doi:10.1115/1.3662552
Kailath, T. (1980). Linear Systems. Prentice Hall.
Kailath, T., Sayed, A. H., & Hassibi, B. (2000). Linear Estimation. Prentice Hall.
Simon, D. (2006). Optimal State Estimation: Kalman, H∞, and Nonlinear Approaches. Wiley.  
doi:10.1002/0470045345
Input and state estimation in structural dynamics
Lourens, E., Reynders, E., De Roeck, G., Degrande, G., & Lombaert, G. (2012). An augmented Kalman filter for force identification in structural dynamics. Mechanical Systems and Signal Processing, 27, 446–460.  
doi:10.1016/j.ymssp.2011.09.025
Eftekhar Azam, S., Chatzi, E., & Papadimitriou, C. (2015). A dual Kalman filter approach for state estimation via output-only acceleration measurements. Mechanical Systems and Signal Processing, 60–61, 866–886.  
doi:10.1016/j.ymssp.2015.02.001
Unscented filtering and nonlinear structural identification
Julier, S. J., & Uhlmann, J. K. (1997). A new extension of the Kalman filter to nonlinear systems. In Signal Processing, Sensor Fusion, and Target Recognition VI, Proceedings of SPIE, 3068, 182–193.  
doi:10.1117/12.280797
Chatzi, E. N., & Smyth, A. W. (2009). The unscented Kalman filter and particle filter methods for nonlinear structural system identification with non-collocated heterogeneous sensing. Structural Control and Health Monitoring, 16(1), 99–123.  
doi:10.1002/stc.290
Joint input–state–parameter estimation and observability
Dertimanis, V. K., Chatzi, E. N., Eftekhar Azam, S., & Papadimitriou, C. (2019). Input-state-parameter estimation of structural systems from limited output information. Mechanical Systems and Signal Processing, 126, 711–746.  
doi:10.1016/j.ymssp.2019.02.040
Chatzis, M. N., Chatzi, E. N., & Smyth, A. W. (2015). On the observability and identifiability of nonlinear structural and mechanical systems. Structural Control and Health Monitoring, 22(3), 574–593.  
doi:10.1002/stc.1690
Journal articles are cited using their issue publication year. Their online-first publication dates may differ.
Connection to the tutorial examples
Tutorial configuration	Relevant background
Linear 3DOF chain: KF, AKF, and DKF	General filtering theory [1–4]; augmented input–state estimation [5]; dual input–state estimation [6]
Duffing oscillator: EKF and UKF	Nonlinear estimation [4]; unscented filtering [7]; nonlinear structural identification [8]
Linear SDOF with unknown force, stiffness, and damping: dual UKF	Input–state–parameter estimation [9]; observability and parameter identifiability [10]
These connections identify relevant literature; they do not establish that each MATLAB function was written by the corresponding paper authors.
Teaching-material source
Chatzi, E. N., & Dertimanis, V. K. (2020). SM7: Nonlinear State Estimation – The Unscented and Particle Filters. CSZ Block Course, UQ and Data Analysis in Applied Sciences, ETH Chair of Structural Mechanics, ETH Zürich. Lecture slides dated 8 May 2020.
The supplied `sm07.pdf` identifies these authors and provides source material for the nonlinear-filtering presentation. The tutorial adaptation and additional teaching explanations are prepared by Charikleia Stoura.
Duffing-model source note
The original MATLAB example supplied with this tutorial cites “Inman, pp. 250–251.” The book title, edition, and publication year were not specified in that comment. Complete this citation from the original source before presenting it as a fully identified model reference; pagination depends on the edition.
MATLAB implementation credits
Bibliographic references, lecture authorship, and software authorship are distinct credits. Record the original authors and source locations of the MATLAB implementations using the function headers and original distribution.
The following credits remain to be verified:
Implementation group	Files covered	Original source credit
Filter implementations	`linearKalmanFilter.m`, `augmentedKalmanFilter.m`, `dualKalmanFilter.m`, `extendedKalmanFilter.m`, `unscentedKalmanFilter.m`, `dualUnscentedKalmanFilter.m`	Add verified author names, source URL/version, and original license
Structural models and Jacobians	`cubicSpringHarmonic*`, `uncertainSDOF*`, `uncertainDOFForceStateMatrix.m`, `uncertainDOFFeedforwardMatrix.m`	Add verified author names, source URL/version, and original license
Supporting functions	`dlsimn.m`, `rm.m`, and any further dependencies	Add verified author names, source URL/version, and original license
Retain original copyright and license notices with the corresponding files. Credit the teaching adaptation separately from the original implementations.
Live Script document packaging
The distributed `.mlx` document uses packaging templates from jblanco89/matlab-mlx-docs-skill, released under the MIT license. Retain the accompanying `MLX_Format_Template_LICENSE.txt` notice supplied in the tutorial package. This acknowledgment concerns the document container, rather than the filtering algorithms.
