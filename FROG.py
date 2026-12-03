""" 
Welcome to the FROG package! Here I will display quite a bit of my code utilized throughout my project. 

Imports below:

"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import math
import scipy.constants as const
from scipy.interpolate import interp1d
from scipy.ndimage import median_filter
import StackGP as sgp
from StackGP.Wrapper import StackGPRegressor
from scipy.signal import find_peaks, peak_widths

"""
Beginning by a defining a class where the functions load in the spectrometer files (function: load_files()), organize the dataframe correctly (function: cleanup()), then plot the heatmap that should be the same as that seen in there spectrometer software (function: heat_map). NOTE: Pay close attention to the inputs! The inputs get slightly dense especially for the heat_map() function, so it is best to review inputs thoroughly.

"""

class loading_mapping():
    """
    
    For starters we will need to load in the files. The 3 files one should take from the spectrometer in their frequency resolved optical gating (FROG) setup, should consist of a data file (intensities), a wavelengths file, and a time file. Utilizing these, I will load in said files via a function, called loading_files.
    
    """
    
    def load_files(self, filename = 'data_1400_afterBS.dat', wave = 'wavelengths_1400_afterBS.dat', time = 'times_1400_afterBS.dat'):
        spec = pd.read_csv(filename, header = None, delimiter =',')
    
        lam = pd.read_csv(wave, header = None, delimiter =',')
    
        time = pd.read_csv(time, header = None, delimiter =',')
    
        return spec, lam, time
    
    
    """ 
    
    The times correspond to the column labels, the rows correspond to the wavelengths. So below the cleanup function converts the inputted time and lam files into lists, then sets them as the row and column labels respectively.
    
    """
    def cleanup(self, spec, lam, time):
        lam = lam[0].to_list() 
        time = time[0].to_list()
        
        fixed_df = pd.DataFrame(data = spec.values, index = lam, columns = time)
    
        return fixed_df, lam, time
    
    def heat_map(self, df, y, x, frequency_units, time_units, x_boundary, y_boundary, colormap, title_text): 
        #Example inputs: heat_map(df = fixed_df, y = wave_clean, x = times_clean,.. etc.) all obtained from cleanup function. 
    
        """
        
        Heat map plot, showcases frequency (over wavelength) vs. time, with the colors correspconding to intensity.
        
        """
        
        times, wavelength = np.meshgrid(x, y)
        freq = []
        for i in range(len(y)):
            freq.append((const.c *10**9)/(y[i]*10**12)) #Converting from wavelength (nm) to frequency (nm to THz).

        #Normalizing the intensity data utilizing the min-max method to make the maximum intensity 1 and the minimum 0.

        df_  = (df - df.min()) / (df.max() - df.min())
    
        plt.pcolormesh(times, freq, df_, shading = 'nearest', cmap=f'{colormap}')
        plt.colorbar(label='Intensity')
        plt.xlim(x_boundary[0], x_boundary[1])
        plt.ylim(y_boundary[0], y_boundary[1])
        plt.ylabel(f'Frequency ({frequency_units})')
        plt.xlabel(f'Time Delay ({time_units})')
        plt.title(f'{title_text}')
        plt.show()



    def freq(self, wave):
        freq = []
        for i in range(len(wave)):
            freq.append((const.c *10**9)/(wave[i]*10**12)) #Converting from wavelength (nm) to frequency (nm to THz).

        return freq


class obtain_tau():
    def get_tau(self, delta_x):
        """

        If users only have the steps taken by the stage, we can convert that to time delay time using this: "get_tau"    function within the obtain_tau class. This is not mandatory as it is also done in the get_E_sig_SHG function below but if users would like to have the values for the time delay in a list, this is a great function to use. 
        
        """
        tau = []
        for i in range(len(delta_x)):
            tau.append(2*delta_x[i]/const.c)
        return tau

class obtain_field():
    
    def field(self, freq,intensity):
        """

The goal within this function is to setup the field, the projection algorithm will be cleaned up, as well as the docstrings to utilize the obtain field function and continuously tweak it. 

        """
        N = len(freq)
        dt = 0.1
        t = np.arange(-N/2, N/2)*dt
        
        E_sig_guess = np.sqrt(2*math.log(2)*np.exp(-(t[i])**2))

        E_spectrum_t = np.fft.fftshift(np.fft.fft(E_sig_guess, axis=0), axis=0)
        I_t = np.abs(E_spectrum_t) ** 2

        updated_field = np.sqrt(intensity) * np.exp(1j * np.angle(E_spectrum_t))
        

        
        
        return E_spectrum_t, I_t, updated_field

    def delay_stepsize(self, delay_array):
        delay_arr = np.asarray(delay_array, dtype=float).ravel()
        
        return float(np.abs(np.mean(np.diff(delay_arr))))
    
    def frog_projection(self, intensity_2d, delay_array, wavelengths_nm=None, max_iterations=1000, threshold_RMS=0.005, intensity_mask_thresh=0.05):
        """
        Retrieves the complex electric field E(t) and spectral phase from an SHG FROG trace
        using Generalized Projections with exact Fourier delay shifts.
    
        Parameters:
        -----------
        intensity_2d : 2D array or DataFrame, shape (N_f, N_t)
            Measured FROG trace (background-subtracted).
        wavelengths_nm : 1D array of length N_f, optional
            Spectrometer wavelength axis in nm. If provided, interpolates the trace onto
            an evenly spaced frequency grid (with lambda^2 Jacobian) before retrieval.
        delay_step_fs : float
            Physical delay stage step size in femtoseconds (fs).
        max_iterations : int
            Maximum number of projection iterations.
        threshold_RMS : float
            Convergence target for standard FROG G-error (typically 0.005 - 0.01).
        intensity_mask_thresh : float
            Relative spectral intensity threshold (0 to 1) for masking valid spectral phase.
        """
        delay_step_fs = self.delay_stepsize(delay_array)
        c_nm_fs = 299.792458  # Speed of light in nm/fs
        I_raw = intensity_2d.to_numpy() if hasattr(intensity_2d, 'to_numpy') else np.array(intensity_2d, dtype=float)
        I_raw = np.maximum(I_raw, 0.0)  # Ensure no negative noise values
        N_f, N_t = I_raw.shape
    
        # 1. Interpolate from Wavelength (nm) to Evenly Spaced Frequency (PHz = 1/fs)
        if wavelengths_nm is not None:
            wl = np.asarray(wavelengths_nm, dtype=float)
            # Convert SHG wavelengths to frequency (PHz)
            freq_raw = c_nm_fs / wl
            
            # Ensure ascending order for interpolation
            if freq_raw[0] > freq_raw[-1]:
                freq_raw = freq_raw[::-1]
                I_raw = I_raw[::-1, :]
                wl_sorted = wl[::-1]
            else:
                wl_sorted = wl
    
            # Create uniform frequency grid
            freq_grid = np.linspace(freq_raw[0], freq_raw[-1], N_f)
            
            # Apply Jacobian (lambda^2) so spectral energy density is conserved
            I_jac = I_raw * (wl_sorted[:, None] ** 2)
            
            interp_func = interp1d(freq_raw, I_jac, axis=0, kind='linear', bounds_error=False, fill_value=0.0)
            I_meas = np.maximum(interp_func(freq_grid), 0.0)
        else:
            # Assumes I_raw is already on a uniform frequency grid
            I_meas = I_raw
            # Fallback frequency grid if wavelengths weren't supplied (1 PHz span default)
            freq_grid = np.linspace(-0.5, 0.5, N_f)
    
        # 2. Normalize FROG trace once before iteration
        max_I = np.max(I_meas)
        if max_I == 0:
            raise ValueError("Input FROG intensity trace is entirely zero.")
        I_meas = I_meas / max_I
        FROG_mag = np.sqrt(I_meas)
    
        # 3. Build Centered Frequency & Time Grids (in PHz and fs)
        df = freq_grid[1] - freq_grid[0]
        dt = 1.0 / (N_f * df)
        
        # Frequency axis centered at 0 for envelope representation (removes carrier oscillation)
        freq_rel = (np.arange(N_f) - N_f // 2) * df
        t_grid = (np.arange(N_f) - N_f // 2) * dt
    
        # Physical delay axis centered at tau = 0
        tau_array = (np.arange(N_t) - N_t // 2) * delay_step_fs
        
        # Precompute Fourier shift phase matrix: exp(-i * 2*pi * f * tau) -> shape (N_f, N_t)
        shift_phase_matrix = np.exp(-1j * 2.0 * np.pi * freq_rel[:, None] * tau_array[None, :])
    
        # 4. Initial Guess for E(t): Gaussian envelope with slight random phase
        np.random.seed(42)
        tau_guess = max(10.0 * delay_step_fs, 5.0 * dt)
        E_t = np.exp(-0.5 * (t_grid / tau_guess) ** 2) * np.exp(1j * np.random.uniform(-0.1, 0.1, N_f))
        E_t /= np.max(np.abs(E_t))
    
        rms_errors = []
        I_calc = np.zeros_like(I_meas)
    
        # 5. Generalized Projection Loop
        for iteration in range(max_iterations):
            # Compute E(f) and generate all delayed replicas E(t - tau) simultaneously in frequency domain
            E_f = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_t)))
            E_delayed_f = E_f[:, None] * shift_phase_matrix
            E_delayed_t = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E_delayed_f, axes=0), axis=0), axes=0)
    
            # SHG FROG signal field: E_sig(t, tau) = E(t) * E(t - tau)
            E_sig_t = E_t[:, None] * E_delayed_t
    
            # Transform signal field to frequency domain
            E_sig_f = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_sig_t, axes=0), axis=0), axes=0)
            I_calc = np.abs(E_sig_f) ** 2
    
            # Standard FROG G-error using optimal least-squares scaling factor mu
            mu = np.sum(I_meas * I_calc) / (np.sum(I_calc ** 2) + 1e-12)
            rms_error = np.sqrt(np.mean((I_meas - mu * I_calc) ** 2))
            rms_errors.append(rms_error)
    
            if rms_error < threshold_RMS:
                break
    
            # Intensity constraint projection: replace magnitude with sqrt(I_meas), keep phase
            calculated_phase = np.angle(E_sig_f)
            E_sig_f_updated = FROG_mag * np.exp(1j * calculated_phase)
    
            # Back to time domain
            E_sig_t_updated = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E_sig_f_updated, axes=0),axis=0), axes=0)
    
            # Symmetric SHG FROG update for E(t):
            # Term 1: E_sig(t, tau) * conj(E(t - tau))
            term1_num = np.sum(E_sig_t_updated * np.conj(E_delayed_t), axis=1)
            term1_den = np.sum(np.abs(E_delayed_t) ** 2, axis=1)
    
            # Term 2: E_sig(t + tau, tau) * conj(E(t + tau)) shifted via conjugate Fourier shift
            E_sig_shifted_f = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_sig_t_updated, axes=0), axis=0), axes=0)
            E_sig_plus_t = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E_sig_shifted_f * np.conj(shift_phase_matrix), axes=0), axis=0), axes=0)
            E_plus_t = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E_f[:, None] * np.conj(shift_phase_matrix), axes=0), axis=0), axes=0)
    
            term2_num = np.sum(E_sig_plus_t * np.conj(E_plus_t), axis=1)
            term2_den = np.sum(np.abs(E_plus_t) ** 2, axis=1)
    
            E_t = (term1_num + term2_num) / (term1_den + term2_den + 1e-12)
            E_t /= (np.max(np.abs(E_t)) + 1e-12)

            max_tau = np.max(np.abs(tau_array)) * 1.8
            time_window = np.exp(-0.5 * (t_grid / max_tau) ** 8)
            E_t = E_t * time_window
    
        # 6. Final Phase Extraction (Outside the loop)
        temporal_phase = np.unwrap(np.angle(E_t))
    
        E_f_final = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_t)))
        spec_intensity = np.abs(E_f_final) ** 2
        spec_intensity /= (np.max(spec_intensity) + 1e-12)
    
        # Mask valid spectral bandwidth so low-intensity noise doesn't ruin polynomial fitting
        valid_mask = spec_intensity > intensity_mask_thresh
        lfreq_valid = freq_rel[valid_mask] * 1e15  # Convert PHz (1/fs) to Hz for your MATLAB GDD/TOD formula
        spectral_phase_valid = np.unwrap(np.angle(E_f_final[valid_mask]))
    
        return E_t, rms_errors, I_calc, temporal_phase, lfreq_valid, spectral_phase_valid

    def calculate_pulse_duration(self, E_t, wavelengths_nm=None, N_f=None):
        """
        Calculates the temporal intensity FWHM (pulse duration) in femtoseconds (fs)
        from the retrieved complex electric field E(t).
        """
        c_nm_fs = 299.792458  # Speed of light in nm/fs
        
        # Reconstruct time step dt (in fs) from wavelengths_nm
        if wavelengths_nm is not None:
            wl = np.asarray(wavelengths_nm, dtype=float)
            freq_raw = c_nm_fs / wl
            freq_span = np.abs(freq_raw[-1] - freq_raw[0])
            N = len(wl) if N_f is None else N_f
            df = freq_span / (N - 1)
            dt = 1.0 / (N * df)
        else:
            # Matches the 1 PHz fallback span in frog_projection
            N = len(E_t)
            dt = 1.0 / (N * (1.0 / (N - 1)))
    
        # 1. Compute normalized temporal intensity I(t) = |E(t)|^2
        intensity_t = np.abs(E_t) ** 2
        intensity_t /= np.max(intensity_t)
    
        # 2. Build time axis in fs
        t_grid = np.arange(len(E_t)) * dt
    
        # 3. Find where intensity crosses 0.5 (half maximum) with linear interpolation
        half_max = 0.5
        above = intensity_t >= half_max
        crossings = np.where(np.diff(above.astype(int)) != 0)[0]
    
        if len(crossings) < 2:
            raise ValueError("Could not find clear rising and falling half-maximum crossings.")
    
        # Interpolate exact left (rising) crossing time
        i_left = crossings[0]
        t_left = t_grid[i_left] + (half_max - intensity_t[i_left]) / (intensity_t[i_left + 1] - intensity_t[i_left]) * dt
    
        # Interpolate exact right (falling) crossing time
        i_right = crossings[-1]
        t_right = t_grid[i_right] + (half_max - intensity_t[i_right]) / (intensity_t[i_right + 1] - intensity_t[i_right]) * dt
    
        fwhm_fs = float(t_right - t_left)
        return fwhm_fs

    def calc_gdd(self, lfreq_valid, spectral_phase_valid, deg=3):
        """
        Fits a polynomial to the spectral phase (in rad vs. Hz) and returns GDD in fs^2.
        """
        # Fit polynomial: p = [p1 (f^5), p2 (f^4), p3 (f^3), p4 (f^2), p5 (f^1), p6]
        p = np.polyfit(lfreq_valid, spectral_phase_valid, deg=deg)
        
        # Quadratic coefficient is p[-3] (which equals p[3] when deg=5)
        p4 = p[-3]
        gdd_fs2 = p4 * 1e30 / (2 * np.pi**2)
        return float(gdd_fs2)

    def calc_tod(self, lfreq_valid, spectral_phase_valid, deg=3):
        """
        Fits a polynomial to the spectral phase (in rad vs. Hz) and returns TOD in fs^3.
        """
        # Fit polynomial: p = [p1 (f^5), p2 (f^4), p3 (f^3), p4 (f^2), p5 (f^1), p6]
        p = np.polyfit(lfreq_valid, spectral_phase_valid, deg=deg)
        
        # Cubic coefficient is p[-4] (which equals p[2] when deg=5)
        p3 = p[-4]
        tod_fs3 = p3 * 1e45 * 3 / (4 * np.pi**3)
        return float(tod_fs3)
        
    def extract_pulse_profiles(self, E_t, wavelengths_nm):
        """
        Computes smooth temporal intensity I(t), temporal phase phi(t),
        fundamental wavelength axis, spectral intensity I(lambda), and spectral phase phi(lambda)
        directly from your retrieved E_t.
        """
        c_nm_fs = 299.792458
        N_f = len(E_t)
    
        # 1. Reconstruct frequency spacing df from cropped SHG wavelengths
        wl_shg = np.asarray(wavelengths_nm, dtype=float)
        freq_shg = c_nm_fs / wl_shg
        f_min, f_max = np.min(freq_shg), np.max(freq_shg)
    
        freq_grid_shg = np.linspace(f_min, f_max, N_f)
        df = freq_grid_shg[1] - freq_grid_shg[0]
        freq_rel = (np.arange(N_f) - N_f // 2) * df
    
        # 2. Center pulse peak at t = 0 and compute E_f via FFT
        peak_idx_t = np.argmax(np.abs(E_t) ** 2)
        E_t_centered = np.roll(E_t, N_f // 2 - peak_idx_t)
        E_f = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_t_centered)))

        # Filter out unconstrained periodic echoes (> ±250 fs) AFTER retrieval for clean plotting
        t_raw = (np.arange(N_f) - N_f // 2) * (1.0 / (N_f * df))
        E_t_centered = E_t_centered * np.exp(-0.5 * (t_raw / 220.0) ** 6)

        # 3. Zero-pad E_f to 2048 points for a silky-smooth time-domain curve
        N_smooth = 2048
        pad_left = (N_smooth - N_f) // 2
        pad_right = (N_smooth - N_f) - pad_left
        E_f_padded = np.pad(E_f, (pad_left, pad_right), mode='constant')
    
        E_t_smooth = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E_f_padded)))
        dt_smooth = 1.0 / (N_smooth * df)
        t_grid = (np.arange(N_smooth) - N_smooth // 2) * dt_smooth
    
        I_t = np.abs(E_t_smooth) ** 2
        I_t /= np.max(I_t)
        phi_t = np.unwrap(np.angle(E_t_smooth))
        phi_t -= phi_t[N_smooth // 2]  # Reference phase to 0 rad at peak
    
        # 4. Compute Spectral Intensity I(lambda) and Spectral Phase phi(lambda)
        I_f = np.abs(E_f) ** 2
        phi_f = np.unwrap(np.angle(E_f))
        phi_f -= phi_f[np.argmax(I_f)]  # Reference spectral phase to 0 rad at peak
    
        f0_shg = np.sum(freq_grid_shg * I_f) / np.sum(I_f)
        f0_fund = 0.5 * f0_shg
        freq_fund = f0_fund + freq_rel
    
        pos_mask = freq_fund > 0
        wavelength_fund_nm = c_nm_fs / freq_fund[pos_mask]
        I_lambda = I_f[pos_mask] / (wavelength_fund_nm ** 2)
        I_lambda /= np.max(I_lambda)
        phi_lambda = phi_f[pos_mask]
    
        sort_idx = np.argsort(wavelength_fund_nm)
        return t_grid, I_t, phi_t, wavelength_fund_nm[sort_idx], I_lambda[sort_idx], phi_lambda[sort_idx], E_f

    def preprocess_frog_trace(self, intensity_2d, wavelengths_nm, delay_array, shg_center_nm=700, shg_window_nm=100.0):
        """
        1. Removes hot pixels/cosmic rays with a 3x3 median filter.
        2. Subtracts edge background noise.
        3. Crops around shg_center_nm (or detected peak) and centers delay at tau = 0.
        """
        I_raw = intensity_2d.to_numpy() if hasattr(intensity_2d, 'to_numpy') else np.array(intensity_2d, dtype=float)
        wl = np.asarray(wavelengths_nm, dtype=float)
        tau = np.asarray(delay_array, dtype=float)
    
        # 1. Remove single-pixel cosmic rays / hot pixels first
        I_despiked = median_filter(I_raw, size=3)
    
        # 2. Subtract background using first 5 and last 5 delay columns
        bg = 0.5 * (np.mean(I_despiked[:, :5], axis=1, keepdims=True) + np.mean(I_despiked[:, -5:], axis=1, keepdims=True))
        I_clean = np.maximum(I_despiked - bg, 0.0)
    
        # 3. Crop around known SHG center wavelength (or auto-detect on despiked data)
        if shg_center_nm is None:
            spec_marginal = np.sum(I_clean, axis=1)
            shg_center_nm = wl[np.argmax(spec_marginal)]
            print(f"Auto-detected SHG center wavelength: {shg_center_nm:.2f} nm")
    
        wl_mask = np.abs(wl - shg_center_nm) <= (shg_window_nm / 2.0)
        I_cropped = I_clean[wl_mask, :]
        wl_cropped = wl[wl_mask]
    
        # Gentle noise floor cutoff (0.2% of peak) AFTER cropping to the real signal region
        I_cropped[I_cropped < 0.002 * np.max(I_cropped)] = 0.0
    
        # 4. Center delay axis at peak overlap (tau = 0)
        delay_marginal = np.sum(I_cropped, axis=0)
        peak_tau = tau[np.argmax(delay_marginal)]
        tau_centered = tau - peak_tau
    
        return I_cropped, wl_cropped, tau_centered
        

class plotting():
    def plot_temporal_profile(self, t_grid, I_t, phi_t, fwhm_fs, intensity_thresh=0.05, x_span_factor=4.0, phase_ylim=(-3.5, 3.5), ax=None,show=True):
        """
        Plots Panel 3: Normalized temporal intensity I(t) and retrieved temporal phase phi(t)
        vs. time (fs) on a dual-axis plot.
    
        Parameters:
        -----------
        t_grid : 1D array
            Centered time axis in femtoseconds (fs).
        I_t : 1D array
            Normalized temporal intensity profile (0 to 1).
        phi_t : 1D array
            Unwrapped temporal phase profile in radians.
        fwhm_fs : float
            Retrieved pulse duration (FWHM) in femtoseconds (fs).
        intensity_thresh : float
            Relative intensity threshold below which phi(t) is masked to NaN.
        x_span_factor : float
            Sets x-axis limits to [-x_span_factor * fwhm_fs, +x_span_factor * fwhm_fs].
        phase_ylim : tuple of (float, float) or None
            Y-axis limits for the temporal phase axis (rad). If None, auto-scales to valid phase.
        ax : matplotlib.axes.Axes, optional
            Existing subplot axis to draw onto (for multi-panel dashboards).
        show : bool
            Whether to call plt.show() immediately.
        """
        # 1. Mask out low-intensity wings so phase noise outside the pulse doesn't clutter the plot
        phi_t_masked = np.where(I_t >= intensity_thresh, phi_t, np.nan)
    
        # 2. Create figure/axes (or draw onto an existing subplot axis if provided)
        if ax is None:
            fig, ax1 = plt.subplots(figsize=(7, 5))
        else:
            ax1 = ax
            fig = ax1.figure
    
        ax2 = ax1.twinx()
    
        l1 = ax1.plot(t_grid, I_t, color='red', lw=2, label='$I(t)$')
        ax1.fill_between(t_grid, I_t, color='red', alpha=0.12)
    
        l2 = ax2.plot(t_grid, phi_t_masked, color='blue', lw=2, label='$\\phi(t)$')
    
        # 3. Zoom X-axis around the main pulse at t = 0
        x_limit = max(x_span_factor * fwhm_fs, 100.0)
        ax1.set_xlim(-x_limit, x_limit)
        ax1.set_ylim(0, 1.05)
    
        # 4. Set clean Y-axis limits for temporal phase
        if phase_ylim is not None:
            ax2.set_ylim(phase_ylim)
        else:
            valid_phi = phi_t_masked[~np.isnan(phi_t_masked)]
            if len(valid_phi) > 0:
                ax2.set_ylim(np.min(valid_phi) - 1.0, np.max(valid_phi) + 1.0)
    
        ax1.set_xlabel("Time (fs)")
        ax1.set_ylabel("$I(t)$", color='red')
        ax2.set_ylabel("$\\phi(t)$ (rad)", color='blue')
        ax1.set_title(f"Temporal Profile (FWHM = {fwhm_fs:.1f} fs)")
    
        lines = l1 + l2
        ax1.legend(lines, [l.get_label() for l in lines], loc="upper right")
    
        if show:
            plt.show()
    
        return fig, (ax1, ax2)
     
    def plot_spectral_profile(self, wl_fund, I_lam, phi_lam, lfreq_valid, spectral_phase_valid, gdd, tod, deg=3, intensity_thresh=0.05, ax=None, show=True):
        """
        Plotting Normalized spectral intensity I(lambda), retrieved spectral phase phi(lambda),
        and the polynomial phase fit on a dual-axis plot.
        """
        c_nm_fs = 299.792458
    
        # 1. Fit polynomial to valid spectral phase
        p = np.polyfit(lfreq_valid, spectral_phase_valid, deg=deg)
    
        # 2. Evaluate the polynomial fit across wl_fund so it aligns point-for-point with phi_lam
        f0_fund = np.sum((c_nm_fs / wl_fund) * I_lam) / np.sum(I_lam)
        freq_rel_hz = ((c_nm_fs / wl_fund) - f0_fund) * 1e15
        phi_fit = np.polyval(p, freq_rel_hz)
    
        # Center vertical offset using intensity-weighted mean so the fit sits cleanly on phi_lam
        phi_fit += np.average(phi_lam - phi_fit, weights=I_lam)
    
        # 3. Mask out low-intensity wings so edge noise doesn't clutter the plot
        phi_lam_masked = np.where(I_lam >= intensity_thresh, phi_lam, np.nan)
        phi_fit_masked = np.where(I_lam >= intensity_thresh, phi_fit, np.nan)
    
        # 4. Create figure/axes (or draw onto an existing subplot axis if provided)
        if ax is None:
            fig, ax1 = plt.subplots(figsize=(7, 5))
        else:
            ax1 = ax
            fig = ax1.figure
    
        ax2 = ax1.twinx()
    
        l1 = ax1.plot(wl_fund, I_lam, color='red', lw=2, label='$I(\\lambda)$')
        ax1.fill_between(wl_fund, I_lam, color='red', alpha=0.12)
    
        l2 = ax2.plot(wl_fund, phi_lam_masked, color='blue', lw=2, label='$\\phi(\\lambda)$')
        l3 = ax2.plot(wl_fund, phi_fit_masked, 'k:', lw=2.2, label=f'Poly{deg} Fit')
    
        # Zoom X-axis to active spectrum
        active_wl = wl_fund[I_lam >= 0.01]
        if len(active_wl) > 0:
            margin = 0.25 * (active_wl[-1] - active_wl[0])
            ax1.set_xlim(active_wl[0] - margin, active_wl[-1] + margin)
    
        ax1.set_ylim(0, 1.05)
    
        # Zoom right Y-axis cleanly around the valid phase range
        valid_phi = phi_lam_masked[~np.isnan(phi_lam_masked)]
        if len(valid_phi) > 0:
            ax2.set_ylim(np.min(valid_phi) - 1.0, np.max(valid_phi) + 1.0)
    
        ax1.set_xlabel("Wavelength (nm)")
        ax1.set_ylabel("$I(\\lambda)$", color='red')
        ax2.set_ylabel("$\\phi(\\lambda)$ (rad)", color='blue')
        ax1.set_title(f"Spectral Profile (GDD = {gdd:.0f} fs², TOD = {tod:.0f} fs³)")
    
        lines = l1 + l2 + l3
        ax1.legend(lines, [l.get_label() for l in lines], loc="upper right")
    
        if show:
            plt.show()
    
        return fig, (ax1, ax2)
