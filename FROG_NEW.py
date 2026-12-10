import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import math
import scipy.constants as const
from scipy.interpolate import interp1d, RegularGridInterpolator
from scipy.ndimage import median_filter
from scipy.signal import find_peaks, peak_widths


class loading_mapping():
    def load_files(self, filename = 'data_1400_afterBS.dat', wave = 'wavelengths_1400_afterBS.dat', time = 'times_1400_afterBS.dat'):
        """
        Loads files in and outputs them as pandas dataframes. 
        """
        
        spec = pd.read_csv(filename, header = None, delimiter =',')
        lam = pd.read_csv(wave, header = None, delimiter =',')
        time = pd.read_csv(time, header = None, delimiter =',')
        return spec, lam, time

    def cleanup(self, spec, lam, time):
        """
        Cleans the files up so they are of the correct type and usable for future methods. 
        """
        lam = lam[0].to_list() 
        time = time[0].to_list()
        fixed_df = pd.DataFrame(data = spec.values, index = lam, columns = time)
        return fixed_df, lam, time

    def freq(self, wave):
        """
        Finds the frequency values from the wavelengths (in THz)
        """
        freq = []
        for i in range(len(wave)):
            freq.append((const.c *10**9)/(wave[i]*10**12))
        return freq

    def heat_map(self, df, y, x, frequency_units, time_units, x_boundary, y_boundary, colormap, title_text): 
        """
        Plots the initial heatmap to show the frequency vs. delay time with intensities being the colormap.
        """
        
        times, wavelength = np.meshgrid(x, y)
        freq = []
        for i in range(len(y)):
            freq.append((const.c *10**9)/(y[i]*10**12))

        df_  = (df - df.min()) / (df.max() - df.min())

        plt.pcolormesh(times, freq, df_, shading = 'nearest', cmap=f'{colormap}')
        plt.colorbar(label='Intensity')
        plt.xlim(x_boundary[0], x_boundary[1])
        plt.ylim(y_boundary[0], y_boundary[1])
        plt.ylabel(f'Frequency ({frequency_units})')
        plt.xlabel(f'Time Delay ({time_units})')
        plt.title(f'{title_text}')
        plt.show()

    def heat_map_wave(self, df, y, x, wavelength_units, time_units, x_boundary, y_boundary, colormap, title_text): 
        """
        Plots the initial heatmap to show the wavelength vs. delay time with intensities being the colormap.
        """
        times, wavelengths = np.meshgrid(x, y)

        df_  = (df - df.min()) / (df.max() - df.min())

        plt.pcolormesh(times, wavelengths, df_, shading = 'nearest', cmap=f'{colormap}')
        plt.colorbar(label='Intensity')
        plt.xlim(x_boundary[0], x_boundary[1])
        plt.ylim(y_boundary[0], y_boundary[1])
        plt.ylabel(f'Wavelength ({wavelength_units})')
        plt.xlabel(f'Time Delay ({time_units})')
        plt.title(f'{title_text}')
        plt.show()

    def get_retrieved_axes(self, I_trace, raw_df, wavelengths_nm, delay_array):
        """
        Helps format the code to get an individual heatmap for the final retrieved heatmap values, ie. the retrieved intensities. There was a scaling issue at first, this fixes it.
        """
        c_nm_fs = 299.792458
        I_arr = np.asarray(I_trace, dtype=float)
        N_f, N_t = I_arr.shape

        # 1. Match the cropped SHG wavelength window used in frog_projection
        wl_arr = np.asarray(wavelengths_nm, dtype=float).ravel()
        if len(wl_arr) != N_f:
            I_np = raw_df.to_numpy() if hasattr(raw_df, 'to_numpy') else np.asarray(raw_df, dtype=float)
            wl_peak = wl_arr[np.argmax(np.sum(I_np, axis=1))]
            wl_crop = wl_arr[(wl_arr >= wl_peak - 50.0) & (wl_arr <= wl_peak + 50.0)]
        else:
            wl_crop = wl_arr

        # 2. Reconstruct the effective wavelength array corresponding to uniform frequency rows
        freq_grid_PHz = np.linspace(np.min(c_nm_fs / wl_crop), np.max(c_nm_fs / wl_crop), N_f)
        wave_ret_nm = 2.0*c_nm_fs / freq_grid_PHz

        # 3. Center delay axis at t = 0 fs
        t_marg = np.sum(I_arr, axis=0)
        center_col = np.sum(np.arange(N_t) * t_marg) / (np.sum(t_marg) + 1e-12)
        dt_step = float(np.abs(np.mean(np.diff(np.asarray(delay_array, dtype=float).ravel()))))
        times_centered = (np.arange(N_t) - center_col) * dt_step

        return pd.DataFrame(I_arr), wave_ret_nm, times_centered


class obtain_field():
    def delay_stepsize(self, delay_array):
        """
        Calculates the step size taken by the stage within the FROG optical setup. Utilized in frog_projection().
        """
        delay_arr = np.asarray(delay_array, dtype=float).ravel()
        return float(np.abs(np.mean(np.diff(delay_arr))))
    
    def frog_projection(self, intensity_2d, delay_array, wavelengths_nm=None, max_iterations=1000, threshold_RMS=0.005, intensity_mask_thresh=0.05):
        """
        Retrieves the complex electric field E(t) and spectral phase from an SHG FROG trace
        using Generalized Projections with exact Fourier delay shifts. 
        """
        delay_step_fs = self.delay_stepsize(delay_array) #Finding delay step size
        c_nm_fs = 299.792458  # Speed of light in nm/fs
        I_raw = intensity_2d.to_numpy() if hasattr(intensity_2d, 'to_numpy') else np.array(intensity_2d, dtype=float) #Reformatting initial intensities.

        # 1. Subtract dark baseline from delay edges
        edge_cols = max(1, int(0.05 * I_raw.shape[1]))
        bg = 0.5 * (np.mean(I_raw[:, :edge_cols], axis=1, keepdims=True) + np.mean(I_raw[:, -edge_cols:], axis=1, keepdims=True))
        I_raw = np.maximum(I_raw - bg, 0.0)
        if np.max(I_raw) > 0:
            I_raw[I_raw < 0.005 * np.max(I_raw)] = 0.0

        # 2. Auto-crop wide uncropped spectrometer ranges to ~100 nm around SHG peak
        if wavelengths_nm is not None:
            wl = np.asarray(wavelengths_nm, dtype=float).ravel()
            if np.abs(wl[-1] - wl[0]) > 120.0 and np.max(I_raw) > 0:
                f_marg = np.sum(np.where(I_raw >= 0.05 * np.max(I_raw), I_raw, 0.0), axis=1)
                wl_peak = wl[np.argmax(f_marg)]
                wl_mask = (wl >= wl_peak - 50.0) & (wl <= wl_peak + 50.0)
                if np.sum(wl_mask) >= 16:
                    I_raw = I_raw[wl_mask, :]
                    wl = wl[wl_mask]
        else:
            wl = None

        N_f, N_t = I_raw.shape
    
        # 3. Interpolate from Wavelength (nm) to Evenly Spaced Frequency (PHz = 1/fs)
        if wl is not None:
            freq_raw = c_nm_fs / wl
            
            if freq_raw[0] > freq_raw[-1]:
                freq_raw = freq_raw[::-1]
                I_raw = I_raw[::-1, :]
                wl_sorted = wl[::-1]
            else:
                wl_sorted = wl
    
            freq_grid = np.linspace(freq_raw[0], freq_raw[-1], N_f)
            I_jac = I_raw * (wl_sorted[:, None] ** 2)
            
            interp_func = interp1d(freq_raw, I_jac, axis=0, kind='linear', bounds_error=False, fill_value=0.0)
            I_meas = np.maximum(interp_func(freq_grid), 0.0)
        else:
            I_meas = I_raw
            freq_grid = np.linspace(-0.5, 0.5, N_f)
    
        # 4. Normalize FROG trace once before iteration
        max_I = np.max(I_meas)
        if max_I == 0:
            raise ValueError("Input FROG intensity trace is entirely zero.")
        I_meas = I_meas / max_I
        FROG_mag = np.sqrt(I_meas)
    
        # 5. Build Centered Frequency & Time Grids (in PHz and fs)
        df = freq_grid[1] - freq_grid[0]
        dt = 1.0 / (N_f * df)
        
        freq_rel = (np.arange(N_f) - N_f // 2) * df
        t_grid = (np.arange(N_f) - N_f // 2) * dt
    
        # Center delay axis around trace center of mass while keeping exact physical delay_step_fs
        t_marg = np.sum(I_meas, axis=0)
        center_col = np.sum(np.arange(N_t) * t_marg) / (np.sum(t_marg) + 1e-12)
        tau_array = (np.arange(N_t) - center_col) * delay_step_fs
        
        shift_phase_matrix = np.exp(-1j * 2.0 * np.pi * freq_rel[:, None] * tau_array[None, :])
    
        # 6. Initial Guess for E(t): Gaussian envelope with slight random phase
        np.random.seed(42)
        tau_guess = max(10.0 * delay_step_fs, 5.0 * dt)
        E_t = np.exp(-0.5 * (t_grid / tau_guess) ** 2) * np.exp(1j * np.random.uniform(-0.1, 0.1, N_f))
        E_t /= np.max(np.abs(E_t))
    
        rms_errors = []
        I_calc = np.zeros_like(I_meas)
    
        # 7. Generalized Projection Loop
        for iteration in range(max_iterations):
            E_f = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_t)))
            E_delayed_f = E_f[:, None] * shift_phase_matrix
            E_delayed_t = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E_delayed_f, axes=0), axis=0), axes=0)
    
            E_sig_t = E_t[:, None] * E_delayed_t
    
            E_sig_f = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_sig_t, axes=0), axis=0), axes=0)
            I_calc = np.abs(E_sig_f) ** 2
    
            mu = np.sum(I_meas * I_calc) / (np.sum(I_calc ** 2) + 1e-12)
            rms_error = np.sqrt(np.mean((I_meas - mu * I_calc) ** 2))
            rms_errors.append(rms_error)
    
            if rms_error < threshold_RMS:
                break
    
            calculated_phase = np.angle(E_sig_f)
            E_sig_f_updated = FROG_mag * np.exp(1j * calculated_phase)
    
            E_sig_t_updated = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(E_sig_f_updated, axes=0), axis=0), axes=0)
    
            term1_num = np.sum(E_sig_t_updated * np.conj(E_delayed_t), axis=1)
            term1_den = np.sum(np.abs(E_delayed_t) ** 2, axis=1)
    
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
    
        # 8. Final Phase Extraction
        temporal_phase = np.unwrap(np.angle(E_t))
    
        E_f_final = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_t)))
        spec_intensity = np.abs(E_f_final) ** 2
        spec_intensity /= (np.max(spec_intensity) + 1e-12)
    
        valid_mask = spec_intensity > intensity_mask_thresh
        lfreq_valid = freq_rel[valid_mask] * 1e15
        spectral_phase_valid = np.unwrap(np.angle(E_f_final))[valid_mask]

        return E_t, temporal_phase, E_f_final, lfreq_valid, spectral_phase_valid, I_meas, mu * I_calc, rms_errors, wl

    def calculate_pulse_duration(self, E_t, wavelengths_nm=None, N_f=None):
        """
        Calculates the temporal intensity FWHM (pulse duration) in femtoseconds (fs)
        from the retrieved complex electric field E(t).
        """
        c_nm_fs = 299.792458 
        
        if wavelengths_nm is not None:
            wl = np.asarray(wavelengths_nm, dtype=float)
            freq_raw = c_nm_fs / wl
            freq_span = np.abs(freq_raw[-1] - freq_raw[0])
            N = len(wl) if N_f is None else N_f
            df = freq_span / (N - 1)
            dt = 1.0 / (N * df)
        else:
            N = len(E_t)
            dt = 1.0 / (N * (1.0 / (N - 1)))
    
        intensity_t = np.abs(E_t) ** 2
        intensity_t /= np.max(intensity_t)
    
        t_grid = np.arange(len(E_t)) * dt
    
        half_max = 0.5
        above = intensity_t >= half_max
        crossings = np.where(np.diff(above.astype(int)) != 0)[0]
    
        if len(crossings) < 2:
            raise ValueError("Could not find clear rising and falling half-maximum crossings.")
    
        i_left = crossings[0]
        t_left = t_grid[i_left] + (half_max - intensity_t[i_left]) / (intensity_t[i_left + 1] - intensity_t[i_left]) * dt
    
        i_right = crossings[-1]
        t_right = t_grid[i_right] + (half_max - intensity_t[i_right]) / (intensity_t[i_right + 1] - intensity_t[i_right]) * dt
    
        fwhm_fs = float(t_right - t_left)
        return fwhm_fs

    def calc_gdd(self, lfreq_valid, spectral_phase_valid, deg=3):
        """
        Fits a polynomial to the spectral phase (in rad vs. Hz) and returns GDD in fs^2.
        """
        p = np.polyfit(lfreq_valid, spectral_phase_valid, deg=deg)
        p4 = p[-3]
        gdd_fs2 = p4 * 1e30 / (2 * np.pi**2)
        return float(gdd_fs2)

    def calc_tod(self, lfreq_valid, spectral_phase_valid, deg=3):
        """
        Fits a polynomial to the spectral phase (in rad vs. Hz) and returns TOD in fs^3.
        """
        p = np.polyfit(lfreq_valid, spectral_phase_valid, deg=max(deg, 3))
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
    
        wl_shg = np.asarray(wavelengths_nm, dtype=float)
        freq_shg = c_nm_fs / wl_shg
        f_min, f_max = np.min(freq_shg), np.max(freq_shg)
    
        freq_grid_shg = np.linspace(f_min, f_max, N_f)
        df = freq_grid_shg[1] - freq_grid_shg[0]
        freq_rel = (np.arange(N_f) - N_f // 2) * df
    
        peak_idx_t = np.argmax(np.abs(E_t) ** 2)
        E_t_centered = np.roll(E_t, N_f // 2 - peak_idx_t)
        E_f = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(E_t_centered)))

        t_raw = (np.arange(N_f) - N_f // 2) * (1.0 / (N_f * df))
        E_t_centered = E_t_centered * np.exp(-0.5 * (t_raw / 220.0) ** 6)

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
        phi_t -= phi_t[N_smooth // 2]
    
        I_f = np.abs(E_f) ** 2
        phi_f = np.unwrap(np.angle(E_f))
        phi_f -= phi_f[np.argmax(I_f)]
    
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

    def analyze_pulse(self, intensity_2d, delay_array, wavelengths_nm=None, max_iterations=1000, threshold_RMS=0.005, intensity_mask_thresh=0.05, deg=3):
        E_t, temporal_phase, E_f_final, lfreq_valid, spectral_phase_valid, I_meas, I_retrieved, rms_errors, wl_used = self.frog_projection(intensity_2d, delay_array, wavelengths_nm, max_iterations, threshold_RMS, intensity_mask_thresh)

        fwhm_fs = self.calculate_pulse_duration(E_t, wavelengths_nm=wl_used)
        gdd = self.calc_gdd(lfreq_valid, spectral_phase_valid, deg=deg)
        tod = self.calc_tod(lfreq_valid, spectral_phase_valid, deg=deg)
        t_grid, I_t, phi_t, wl_fund, I_lam, phi_lam, E_f = self.extract_pulse_profiles(E_t, wl_used)

        return {
            'E_t': E_t,
            'temporal_phase': temporal_phase,
            'E_f_final': E_f_final,
            'lfreq_valid': lfreq_valid,
            'spectral_phase_valid': spectral_phase_valid,
            'I_measured': I_meas,
            'I_retrieved': I_retrieved,
            'rms_errors': rms_errors,
            'g_error': float(rms_errors[-1]),
            'fwhm_fs': fwhm_fs,
            'gdd': gdd,
            'tod': tod,
            't_smooth': t_grid,
            'I_t_smooth': I_t,
            'phi_t_smooth': phi_t,
            'wl_fund': wl_fund,
            'I_lam': I_lam,
            'phi_lam': phi_lam,
        }

class plotting():
    def plot_temporal_profile(self, t_grid, I_t, phi_t, fwhm_fs, intensity_thresh=0.05, x_span_factor=4.0, phase_ylim=(-3.5, 3.5), ax=None, show=True):
        """
        Plots Panel 3: Normalized temporal intensity I(t) and retrieved temporal phase phi(t)
        vs. time (fs) on a dual-axis plot.
        """
        phi_t_masked = np.where(I_t >= intensity_thresh, phi_t, np.nan)
    
        if ax is None:
            fig, ax1 = plt.subplots(figsize=(7, 5))
        else:
            ax1 = ax
            fig = ax1.figure
    
        ax2 = ax1.twinx()
    
        l1 = ax1.plot(t_grid, I_t, color='red', lw=2, label='$I(t)$')
        ax1.fill_between(t_grid, I_t, color='red', alpha=0.12)
    
        l2 = ax2.plot(t_grid, phi_t_masked, color='blue', lw=2, label='$\\phi(t)$')
    
        x_limit = max(x_span_factor * fwhm_fs, 100.0)
        ax1.set_xlim(-x_limit, x_limit)
        ax1.set_ylim(0, 1.05)
    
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
        Plots normalized spectral intensity I(lambda), retrieved spectral phase phi(lambda),
        and the polynomial phase fit directly aligned with phi(lambda), displaying your passed-in gdd and tod.
        """
        c_nm_fs = 299.792458

        # 1. Fit polynomial directly to the plotted phi_lam over the active spectrum so the curve aligns
        f0_fund = np.sum((c_nm_fs / wl_fund) * I_lam) / np.sum(I_lam)
        freq_rel_hz = ((c_nm_fs / wl_fund) - f0_fund) * 1e15

        valid = (I_lam >= intensity_thresh) & (~np.isnan(phi_lam))
        p = np.polyfit(freq_rel_hz[valid], phi_lam[valid], deg=deg)
        phi_fit = np.polyval(p, freq_rel_hz)

        # 2. Mask out low-intensity wings
        phi_lam_masked = np.where(I_lam >= intensity_thresh, phi_lam, np.nan)
        phi_fit_masked = np.where(I_lam >= intensity_thresh, phi_fit, np.nan)

        # 3. Create figure/axes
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

        active_wl = wl_fund[I_lam >= 0.01]
        if len(active_wl) > 0:
            margin = 0.25 * (active_wl[-1] - active_wl[0])
            ax1.set_xlim(active_wl[0] - margin, active_wl[-1] + margin)

        ax1.set_ylim(0, 1.05)

        valid_phi = phi_lam_masked[~np.isnan(phi_lam_masked)]
        if len(valid_phi) > 0:
            ax2.set_ylim(np.min(valid_phi) - 1.0, np.max(valid_phi) + 1.0)

        ax1.set_xlabel("Wavelength (nm)")
        ax1.set_ylabel("$I(\\lambda)$", color='red')
        ax2.set_ylabel("$\\phi(\\lambda)$ (rad)", color='blue')
        # Uses your exact passed-in gdd and tod variables
        ax1.set_title(f"Spectral Profile (GDD = {gdd:.0f} fs², TOD = {tod:.0f} fs³)")

        lines = l1 + l2 + l3
        ax1.legend(lines, [l.get_label() for l in lines], loc="upper right")

        if show:
            plt.show()

        return fig, (ax1, ax2)

    def plot_frog_traces(
        self,
        I_measured,
        I_retrieved,
        wavelengths_nm,
        delay_array,
        g_error=None,
        x_boundary=(-200, 200),
        y_boundary=None,
        colormap="viridis",
        axes=None,
        show=True,
    ):
        """
        Plots side-by-side Measured and Retrieved SHG FROG traces in Frequency (THz) vs. Time Delay (fs).
        """
        c_nm_fs = 299.792458
        I_meas = np.asarray(I_measured, dtype=float)
        I_ret = np.asarray(I_retrieved, dtype=float)
        N_f, N_t = I_meas.shape

        wl_arr = np.asarray(wavelengths_nm, dtype=float).ravel()
        if np.abs(wl_arr[-1] - wl_arr[0]) > 120.0 and len(wl_arr) != N_f:
            wl_peak = wl_arr[len(wl_arr) // 2]
            wl_arr = wl_arr[(wl_arr >= wl_peak - 50.0) & (wl_arr <= wl_peak + 50.0)]

        f_min_THz = np.min(c_nm_fs / wl_arr) * 1000.0
        f_max_THz = np.max(c_nm_fs / wl_arr) * 1000.0
        freq_grid_THz = np.linspace(f_min_THz, f_max_THz, N_f)

        t_marg = np.sum(I_meas, axis=0)
        center_col = np.sum(np.arange(N_t) * t_marg) / (np.sum(t_marg) + 1e-12)
        dt_step = float(np.abs(np.mean(np.diff(np.asarray(delay_array, dtype=float).ravel()))))
        times_centered = (np.arange(N_t) - center_col) * dt_step

        if axes is None:
            fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), sharey=True)
        else:
            fig = axes[0].figure

        ret_title = (
            f"Retrieved FROG Trace (G = {g_error:.4f})"
            if g_error is not None
            else "Retrieved FROG Trace"
        )

        for ax, trace, title in zip(
            axes,
            [I_meas / (np.max(I_meas) + 1e-12), I_ret / (np.max(I_ret) + 1e-12)],
            ["Measured FROG Trace", ret_title],
        ):
            im = ax.pcolormesh(
                times_centered, freq_grid_THz, trace, shading="auto", cmap=colormap
            )
            if x_boundary is not None:
                ax.set_xlim(x_boundary[0], x_boundary[1])
            if y_boundary is not None:
                ax.set_ylim(y_boundary[0], y_boundary[1])
            ax.set_xlabel("Time Delay (fs)")
            ax.set_title(title)
            fig.colorbar(im, ax=ax, label="Normalized Intensity")

        axes[0].set_ylabel("Frequency (THz)")
        axes[1].set_ylabel("Frequency (THz)")
        plt.tight_layout()

        if show:
            plt.show()

        return fig, axes
