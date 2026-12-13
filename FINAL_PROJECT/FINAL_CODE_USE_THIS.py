### FINAL CODE PROJECT -- USER FRIENDLY/ACCESSIBLE
### Gabi Oliva
### Computational Methods

# FUNCTIONS:

# Building the Line Model
def gaussian(x, A, mu, sigma):
    """
    Gaussian Model for Line Fitting of the form:   Gaussian = Ae^(-(x-mu)^2/(2sigma^2))
    Inputs:
        x: array or single value to evaluate the Gaussian
        A: amplitude of the Gaussian
        mu: Center of the Gaussian
        sigma: the standard deviation of the Gaussian

    Returns:
        Evaluated Gaussian for the given A, mu and sigma at the point(s) in x
    """
    return A * np.exp(-(x - mu) ** 2 / (2 * sigma ** 2))

def line(x, m, b):
    """
    Continuum of the spectra using y = b
    Inputs:
        x: array of values
        b: value to plot y = b
    Returns:
        An array of values at b, the same size as x
    """
    return m * x + b

def line_model(x, A, mu, sigma, m, b):
    """
    Emission Line model using Gaussian and the continuum
    Inputs:
        x: array of values to evaluate the Gaussian
        A: amplitude of the Gaussian
        mu: Center of the Gaussian
        sigma: the standard deviation of the Gaussian
        b: value to plot y = b
    Returns:
        line model
    """
    return gaussian(x, A, mu, sigma) + line(x, m, b)


# Creating the Probability Function
def log_likelihood(theta, x, y, yerr):
    """
    Likelihood function we are using for emcee to run. Presents the maximum
    likelihood assuming gaussian errors.
    L = summation of (y - model)^2/sigma^2
    Getting the log likelihood, this is similar to chi2 = sum((data - model)^2/sigma^2).
    Used in log_probability.
    """
    model = line_model(x, *theta)
    lnL = -0.5 * np.sum((y - model) ** 2 / yerr ** 2)
    return lnL


def log_prior(theta, wave_center, Amp_max, line_window):
    """
    The prior function to be used against the parameters to impose certain criteria for the fitting
    making sure that they do not go and explore weird values.
    Used in log_probability.
    """
    A, mu, sigma, m, b = theta

    wave_window_ang = line_window  # default: 15.0 angstroms, how far the on either side of the wave_center the function is allowed to check

    # the left most bound and right most bound that the central wavelength can vary
    left_mu = wave_center - wave_window_ang  # this is how much mu can vary
    right_mu = wave_center + wave_window_ang  # this is how much mu can vary

    # min and max amplitude of the emission line
    min_A = Amp_max / 8
    max_A = Amp_max * 2

    sigma_window_left = 0.001  # STD of peak
    sigma_window_right = 15

    min_cont = -5e-13  # minimum of the continuum of the spectra

    if (min_A < A < max_A) & (left_mu <= mu <= right_mu) & (sigma_window_left <= sigma < sigma_window_right) & (
            b > min_cont):
        return 0.0
    else:
        return -np.inf


def log_probability(theta, x, y, yerr, first_wave, Amp_max, line_window):  # used in sampler
    """The probability function that will be put into the MCMC based on the prior and likelihood."""
    lp = log_prior(theta, first_wave, Amp_max, line_window)
    if not np.isfinite(lp):
        return -np.inf
    prob = lp + log_likelihood(theta, x, y, yerr)
    return prob


# Making the Initial Guess for the MCMC
def initial_fits(wave, spectrum, err_spec, window, line_center, diagnose=False):
    """
    The initial fit on the data using scipy.curve_fit.
    These curve_fit results will then be passed into emcee as our inital guess
    to do the full MCMC fit later

    Inputs:
        wave: Wavelength Array
        spectrum: Full spectrum array
        err_spec: the Error spectra
        window: the window to look around an emission line in units of the wavelength array
        line_center: The line center of the emission line

    Returns:
        result: The output of curve_fit, an array with output
        in the model np.array([A, mu, sigma, b])
    """

    # the range where the optimization can look between
    min_window = line_center - window
    max_window = line_center + window

    # getting emission line near the line center
    # line_center +/- window
    indx = np.where((min_window < wave) & (wave < max_window))[0]

    spec_window = spectrum[indx]
    wave_window = wave[indx]
    # err_spec_window = err_spec[indx]

    # initial guesses for the optimization
    guess_A = np.amax(spectrum[indx])
    guess_mu = line_center

    # Interpolate the spectrum to get an estimate on sigma by computing the FWHM
    spec_interp = Akima1DInterpolator(wave_window, spec_window)

    # making a wavelength array near the emission line
    x = np.linspace(wave_window[0], wave_window[-1], 10000)

    spec = spec_interp(x)  # applying the wavelength array to the interpolated function

    half_max = np.amax(spec) / 2  # getting the value at half maximum

    idx = np.where(spec > half_max)[0]

    wave_left, wave_right = x[idx[0]], x[idx[-1]]  # getting the left and right most wavelengths

    guess_sigma = (wave_right - wave_left) / 2

    cont_wave = np.append(wave_window[:3], wave_window[-3:])
    cont_spec = np.append(spec_window[:3], spec_window[-3:])

    params = np.polyfit(cont_wave, cont_spec, 1)

    guess_m = params[0]

    guess_b = np.median(spec_window)

    if args.diagnose == True:
        print('Minimization Guesses')
        print(f"A: {guess_A}")
        print(f"mu: {guess_mu}")
        print(f"sigma: {guess_sigma}")
        print(f"m: {guess_m}")
        print(f"b: {guess_b}")
        print()

        # making initial guesses
    x0 = [guess_A, guess_mu, guess_sigma, guess_m, guess_b]

    # making lower and upper bounds to plug into curve_fit
    # similar to the log_prior function --> it will only look between these bounds
    low_bounds = [0, min_window, 0, -5, guess_b / 20]
    # low_bounds = [0, min_window, 0, -5, guess_b / 5]
    # high_bounds = [3 * guess_A, max_window, 500, 5, 2 * abs(guess_b)]
    high_bounds = [3 * guess_A, max_window, 500, 10, 3 * abs(guess_b)]


    # Optimization of the initial gaussian fit
    result, _ = curve_fit(line_model,  # the function we are fitting
                          wave_window,  # the x array
                          spec_window,  # the y array
                          p0=x0,  # the initial guesses
                          bounds=[low_bounds, high_bounds])

    # diagnostic plotting: making sure we are getting the emission line
    if args.diagnose == True:
        print('Minimization Results')
        print(f"A: {result[0]}")
        print(f"mu: {result[1]}")
        print(f"sigma: {result[2]}")
        print(f"m: {result[3]}")
        print(f"b: {result[4]}")
        print()

        xarr = np.linspace(wave_window[0], wave_window[-1], 100)
        plt.figure()
        plt.plot(wave_window, spec_window, color='blue', label='Data')
        plt.scatter(wave_window, spec_window, color='blue')
        plt.plot(xarr, line_model(xarr, *result), color='black', label='Model')
        plt.axhline(0, linestyle='--')
        plt.ylabel('Flux')
        plt.xlabel(r'Wavelength $[$\AA$]')
        plt.title(f'Initial curve_fit Fitting ({object_name} - {line_name})')
        plt.legend()
        plt.show()
    return result


# Running the MCMC
def fitting_line(wave, flux, flux_err, line_center, window_wavelength, run, diagnose=True):
    """
    The code that fits the line using emcee.
    Inputs:
        wave: Wavelength array
        flux: Flux array
        flux_err: Flux error array
        line_center: the line center
        window_wavelength: The window near emission line in units of wavelength
        run: how many iterations to run emcee on default is 3000
        diagnose: An optional argument to output diagnostic plots as the fitting is proceeding
                  Outputs plots from the initial fits, walker locations prior to using emcee and output emcee plots

    Returns:
        emcee_wave: The wavelength array used in the emcee fitting
        emcee_spec: the flux spectra array used in the emcee fitting
        emcee_err: The error array used in the emcee fitting
        emcee_df: the output emcee data frame with parameter values and flux estimates using Flux = A*sigma*sqrt(2 pi)
    """

    # call curve_fit function to get guess from initial fitting
    result = initial_fits(wave, flux, flux_err, window_wavelength, line_center, args.diagnose)

    # getting individual results from the initial fit to then pass into emcee
    guess_A = result[0]
    guess_mu = result[1]
    guess_sigma = result[2]
    guess_m = result[3]
    guess_b = result[4]

    ###########################################################################
    # making walkers so that we can use emcee to explore the parameter space centered on
    # the best results from minimization

    amp_jump = np.random.normal(loc=guess_A,         # centered on best A from curve_fit
                                scale=guess_A / 10,  # can wander 1/10 of the value of A
                                size=32).reshape(-1, 1)

    wavelength_jump = np.random.normal(loc=guess_mu,  # centered on best mu from curve_fit
                                       scale=2,       # can wander +/- 2 Angstroms
                                       size=32).reshape(-1, 1)

    sigma_jump = np.random.normal(loc=guess_sigma,    # centered on best sigma from curve_fit
                                  scale=0.2,        # can wander +/- 0.2 angstroms
                                  size=32).reshape(-1, 1)

    powerm = np.log10(np.abs(guess_m))

    #
    m_jump = np.random.normal(loc=guess_m,             # centered on best b from curve_fit
                              scale=1 * 10 ** powerm,  # making it wander 10^powerm (if m = .05, it can wander .01)
                              size=32).reshape(-1, 1)

    # getting the power of 10 that the linear fit is
    powerb = np.log10(np.abs(guess_b))

    #
    b_jump = np.random.normal(loc=guess_b,              # centered on best b from curve_fit
                              scale=1 * 10 ** powerb,   # making it wander 10^powerb (if b = .05, it can wander .01)
                              size=32).reshape(-1, 1)

    ####################################################################
    # Diagnostic plotting to see if the parameters were jumping large values

    if args.diagnose == True:
        print('Checking the Walker Jumps')
        fig, ax = plt.subplots(nrows=2, ncols=2, constrained_layout=True)
        plt.suptitle(f'Walker Jumps -- {object_name}, {line_name}')
        ax[0, 0].hist(amp_jump)
        ax[0, 0].set_xlabel('Amplitude')

        ax[0, 1].hist(wavelength_jump)
        ax[0, 1].set_xlabel(r'[$\AA$]')

        ax[1, 0].hist(sigma_jump)
        ax[1, 0].set_xlabel(r'$\sigma$')

        ax[1, 1].hist(b_jump)
        ax[1, 1].set_xlabel('b')


        plt.show()

    # stacking along the columns and generating the starting walkers
    starting_walkers = np.hstack((amp_jump,
                                  wavelength_jump,
                                  sigma_jump,
                                  m_jump,
                                  b_jump))

    emcee_window = window_wavelength  # initializing window for emcee around the best result mu

    # getting indexes near the emission line based off of the emcee_window
    # looking at line_center +/- emcee_window
    emcee_indx = np.where((wave >= (line_center - emcee_window)) &
                          (wave <= (line_center + emcee_window)))[0]

    # emcee subsections
    emcee_spec = flux[emcee_indx]
    emcee_wave = wave[emcee_indx]
    emcee_err = flux_err[emcee_indx]

    # initializing walker positions
    pos = starting_walkers
    nwalkers, ndim = pos.shape

    # initializing sampler
    sampler = emcee.EnsembleSampler(nwalkers,  # giving emcee the walker positions
                                    ndim,  # giving it the dimension of the model(same as number of model parameters)
                                    log_probability,  # giving it the log_probability function we made
                                    args=(emcee_wave, emcee_spec, emcee_err, guess_mu, guess_A,window_wavelength)) # arguments to pass into log_probability

    # running emcee for 1000 iterations
    state = sampler.run_mcmc(pos, 1000)
    # reset the sample -->  first 1000 iterations are the burn-in
    sampler.reset()
    # then run emcee for the desired number of iterations (default: 3000)
    sampler.run_mcmc(state, run, progress=False,store=True)

    # getting values back
    flat_samples = sampler.get_chain(flat=True)
    LnL_chain = sampler.flatlnprobability

    emcee_df = pd.DataFrame()
    emcee_df['A']   = flat_samples[:, 0]
    emcee_df['mu']  = flat_samples[:, 1]
    emcee_df['sigma'] = flat_samples[:, 2]
    emcee_df['m']   = flat_samples[:, 3]
    emcee_df['b']   = flat_samples[:, 4]
    emcee_df['LnL'] = LnL_chain[:]

    # removing values where the log_likelihood was infinite bc these were bad fits
    emcee_df = emcee_df[np.isfinite(emcee_df.LnL.values)]

    # getting the flux from the parameter values
    fluxes_emcee = emcee_df['A'] * emcee_df['sigma'] * np.sqrt(2 * np.pi)

    emcee_df['Fluxes'] = fluxes_emcee

    if args.diagnose == True:
        print('Checking Parameter Posterior Distributions')
        fig, ax = plt.subplots(nrows=3,
                               ncols=2,
                               constrained_layout=True)
        plt.suptitle(f'Parameter Posterior Distributions')
        emcee_df.A.hist(ax=ax[0, 0])
        emcee_df.mu.hist(ax=ax[0, 1])
        emcee_df.sigma.hist(ax=ax[1, 0])
        emcee_df.m.hist(ax=ax[1, 1])
        emcee_df.b.hist(ax=ax[2, 0])
        plt.show()

    if args.diagnose == True:
        xarr = np.linspace(emcee_wave[0], emcee_wave[-1], 100)
        plt.figure()
        plt.step(emcee_wave, emcee_spec, color='black', alpha=0.5, label='Data')
        plt.errorbar(emcee_wave, emcee_spec, yerr=emcee_err, fmt='o', color='black')
        plt.plot(xarr, line_model(xarr, *emcee_df.quantile(q=0.5).values[:-2]), label='Model')
        plt.xlabel(r'Wavelength [$\AA$]')
        plt.ylabel('Flux')
        plt.title(f'Input Emcee Spectra and Emcee Fit -- {object_name} {line_name}')
        plt.legend()
        plt.show()

    return emcee_wave, emcee_spec, emcee_err, emcee_df


#########################################################################################################
if __name__ == "__main__":
    # IMPORTS:
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    from astropy.io import fits
    import emcee
    from scipy.signal import medfilt
    from scipy.interpolate import Akima1DInterpolator
    from scipy.optimize import curve_fit
    import argparse


    # ARGPARSE:
    parser = argparse.ArgumentParser(prog='MCMC Fitting Spectral Lines to Make BPT Diagrams',
                                     description="This code uses MCMC to fit individual spectral lines (specifically H-alpha, H-beta, [O III], and [N II]) within spectra of objects observed by HST. Currently, the code is configured to analyze two objects: MRK 573 and NGC 2273. If run by itself without any tags, you will see displayed the posterior distributions of the MCMC for each individual emission line for each object, the line fitting of each individual emission line for each object, and where the objects land on a BPT diagram.")
    parser.add_argument("--runs",
                        type=int,
                        default=3000,  # meters
                        help="Type = Integer. The amount of runs the MCMC will do. Suggested value: 2000 < runs < 5000. Default value: 3000 runs.")
    parser.add_argument("--diagnose",
                        type=bool,
                        default=False,
                        help="Type = Boolean. If True, several plots showing the progress/efficacy of the run will be displayed. Default: False (data are not printed).")
    parser.add_argument("--plot_orig_spectra",
                        type=bool,
                        default=False,
                        help="Type = Boolean. If True, the original spectra before continuum subtraction of the objects will be displayed. Default: False (spectra are not printed).")
    parser.add_argument("--display_bpt",
                        type=bool,
                        default=True,
                        help="If True, the maximum values of the emission lines are calculated/output as well as the corresponding BPT diagram containing the objects is displayed. Default: True (data is printed and BPT diagram is displayed).")
    args = parser.parse_args()

    # DICTIONARY OF AVAILABLE OBJECTS:
    objects = {
        'MRK573': {
            'z': 0.0172,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_mrk573--4631/hst_stis_mrk573--4631_g430l_cspec.fits',
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_mrk573--4631/hst_stis_mrk573--4631_g750m_cspec.fits']},

        'NGC2273': {
            'z': 0.006137579351646,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc2273--4633/hst_stis_ngc2273--4633_g430l_cspec.fits',
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc2273--4633/hst_stis_ngc2273--4633_g750m_cspec.fits']}}

    #############################################################
    #### these spectra did not work well ####
    """
        '3C135': {
            'z': 0.12738,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_3c135--3857/hst_stis_3c135--3857_g750l_cspec.fits']},

        '3C184d1': {
            'z': 0.118115,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_3c184d1--4973/hst_stis_3c184d1--4973_g750l_cspec.fits']},

        'icrfj04': {
            'z': 0.3068,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_icrfj041340d3p111214--4972/hst_stis_icrfj041340d3p111214--4972_g750l_cspec.fits']},

        'LEDA138434': {
            'z': 0.0740712429797016,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_leda138434--5889/hst_stis_leda138434--5889_g430l_cspec.fits',
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_leda138434--5889/hst_stis_leda138434--5889_g750m_cspec.fits']},

        'MRK1506': {
            'z': 0.0330099985,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_mrk1506--4422/hst_stis_mrk1506--4422_g430l_cspec.fits',
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_mrk1506--4422/hst_stis_mrk1506--4422_g750l_cspec.fits']},

    
        'NGC2654': {
            'z': 0.004465318,
           'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc2654--4757/hst_stis_ngc2654--4757_g430m_cspec.fits',
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc2654--4757/hst_stis_ngc2654--4757_g750m_cspec.fits']},

        'NGC278': {
            'z': 0.00209,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc278--3897/hst_stis_ngc278--3897_g430l_cspec.fits',
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc278--3897/hst_stis_ngc278--3897_g750m_cspec.fits']},

        'NGC2787': {
            'z': 0.002322,
            'files': [
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc2787--3898/hst_stis_ngc2787--3898_g430l_cspec.fits',
                'HST_Calib_Spectra/mastDownload/HST/hst_hsla_ngc2787--3898/hst_stis_ngc2787--3898_g750m_cspec.fits']}}
    """
    #############################################################

    # DICTIONARY OF WAVELENGTHS FOR BPT DIAGRAM:
    line_wavelengths = {'Hbeta': 4862,
                        'OIII': 5007,
                        'Halpha': 6564,
                        'NII': 6583}

    # GENERATING RESULTS
    bpt_results = {}

    for object_name, object_info in objects.items():
        print(f"\nFitting object: {object_name}")
        z = object_info['z']
        files = object_info['files']
        bpt_results[object_name] = {}

        for filename in files:   # loop through all files for all objects

            file = fits.open(filename)
            data = file[1].data

            flux = data['FLUX']
            flux_error = data['ERROR']
            wavelength = data['WAVELENGTH']

            max_flux = np.amax(flux)
            min_flux = np.amin(flux)

            min_ferr = np.amin(flux_error)
            max_ferr = np.amax(flux_error)

            min_wave = np.amin(wavelength)
            max_wave = np.amax(wavelength)

            flux_nan = ~np.isnan(flux)
            flux_error_nan = ~np.isnan(flux_error)

            # combining the two masks
            master_mask = flux_nan & flux_error_nan

            # applied mask to the data
            wavelength_cleaned = wavelength[master_mask]
            flux_cleaned = flux[master_mask]
            flux_error_cleaned = flux_error[master_mask]

            max_flux = np.amax(flux_cleaned)
            min_flux = np.amin(flux_cleaned)
            # min_flux = np.amax(flux_cleaned)

            min_ferr = np.amin(flux_error_cleaned)
            max_ferr = np.amax(flux_error_cleaned)

            min_wave = np.amin(wavelength_cleaned)
            max_wave = np.amax(wavelength_cleaned)


            # making flux_cleaned continuum subtracted
            flux_cleaned = np.asarray(flux_cleaned, dtype=np.float64)
            medfilt_window = 101
            continuum_medfilt = medfilt(flux_cleaned, kernel_size=medfilt_window)

            # plotting the Spectrum
            if args.plot_orig_spectra == True:
                print(f'  Reading {filename}')  # print status

                print(f'Minimum flux: {min_flux}')
                print(f'Maximum flux: {max_flux}')
                print(f'Minimum flux error: {min_ferr}')
                print(f'Maximum flux error: {max_ferr}')
                print(f'Minimum wavelength: {min_wave}')
                print(f'Maximum wavelength: {max_wave}')

                plt.figure(figsize=(12, 7))
                plt.plot(wavelength_cleaned, flux_cleaned, color='black', alpha=0.75,label='Original Spectrum')
                plt.plot(wavelength_cleaned, continuum_medfilt, color='red', alpha=1,label='Continuum')
                plt.xlabel(r'Wavelength [$\AA$]')
                plt.ylabel(r'Flux [erg/s/$cm^2$/$\AA$]')
                plt.title(f'{object_name} Spectra and Continuum')
                plt.legend()
                plt.show()

            continuum_subtracted_flux = flux_cleaned - continuum_medfilt
            flux_cleaned = continuum_subtracted_flux

            for line_name, rest_wavelength in line_wavelengths.items():  # loop through all four emission lines

                line_center = rest_wavelength * (1 + z)   # calculate observed wavelength center
                print(f'    Fitting {line_name}: {line_center:.2f} Angstrom')

                if line_name in ['Halpha','NII']:
                    line_window = 12.0 # angstroms

                if line_name in ['OIII','Hbeta']:
                    line_window = 25.0  # angstroms

                if (line_center - line_window < wavelength_cleaned.min() or
                            line_center + line_window > wavelength_cleaned.max()):
                    print(f'        Skipping {line_name}: outside wavelength coverage.')
                    continue

                # Fit emission line

                check_wave, check_flux, check_flux_err, check_df = fitting_line(wavelength_cleaned,
                                                                                flux_cleaned,
                                                                                flux_error_cleaned,
                                                                                line_center,
                                                                                line_window,
                                                                                args.runs,
                                                                                args.diagnose)

                cobaltblue = '#2e37fe'
                # checking the histograms of the posterior distributions on our parameters
                check_df.hist(figsize=(12, 8), bins=50)
                plt.suptitle(f'{object_name} -- {line_name}', fontsize=16)
                plt.tight_layout()
                plt.savefig(f"RESULT_{object_name}_histogram_{line_name}.png")
                plt.show()

                # making a wavelength array from the emcee wavelength array
                xarr = np.linspace(check_wave[0], check_wave[-1], 1000)

                # Getting the median parameters from the emcee fit
                median_param_vals = check_df.quantile(q=0.5).values[:-2]  # We use the [:-2] because the last two columns
                # are LnL and Flux
                # We do not need those for the line_model


                line_model_median_values = line_model(xarr, *median_param_vals)
                max_val = np.max(line_model_median_values)
                sci_notif_line_model_median_values = 10 ** 15 * max_val
                bpt_results[object_name][line_name] = max_val # ** save to bpt results

                plt.figure(figsize=(10, 7))
                plt.step(check_wave, check_flux, where='mid', color='cadetblue', label='Data')
                plt.errorbar(check_wave, check_flux, yerr=check_flux_err, fmt='o', color='cadetblue')
                plt.plot(xarr, line_model(xarr, *median_param_vals), label='Model', color=cobaltblue)
                plt.axhline(np.max(line_model_median_values), label=f"Max = {sci_notif_line_model_median_values:.3f}e-15",
                            color="red")
                plt.title(f"{line_name} Line Fitting for {object_name}")
                plt.xlabel(r"Wavelength [$\AA$]")
                plt.ylabel(r"$F_\lambda \ [erg \ cm^{-2} s^{-1} \AA^{-1}$]")
                plt.legend()
                plt.savefig(f"RESULT_{object_name}_fit_{line_name}.png")
                plt.show()


    if args.display_bpt == True:
        bpt_coordinates = {}
        for object_name, line_results in bpt_results.items():

            x_point = line_results['NII'] / line_results['Halpha']
            y_point = line_results['OIII'] / line_results['Hbeta']

            x_log = np.log10(x_point)
            y_log = np.log10(y_point)

            bpt_coordinates[object_name] = {'x': x_log, 'y': y_log}

            print(f'\n{object_name}')
            print(f'x = {x_log:.4f}')
            print(f'y = {y_log:.4f}')

        x = np.linspace(-2.0, 0.04, 1000)
        y_kauffmann = 0.61 / (x - 0.05) + 1.3  #  Kauffmann et al. (2003)
        y_kewley = 0.61 / (x - 0.47) + 1.19  # Kewley et al. (2001)

            # start the figure
        plt.figure(figsize=(9, 7))
        plt.plot(x, y_kauffmann, color='blue', linestyle='--', label='Kauffmann et al. (2003)')
        plt.plot(x, y_kewley, color='red', linestyle='-', label='Kewley et al. (2001)')

        for object_name, coordinates in bpt_coordinates.items():
            plt.scatter(coordinates['x'], coordinates['y'], s=80, label=object_name)
            plt.annotate(object_name,(coordinates['x'], coordinates['y']),   # label the points
                             xytext=(5, 5), textcoords='offset points', fontsize=9)

        plt.xlabel(r'$\log_{10}([NII]/H\alpha)$', fontsize=14)
        plt.ylabel(r'$\log_{10}([OIII]/H\beta)$', fontsize=14)
        plt.title('BPT Diagram', fontsize=16)

        plt.ylim(-1, 1.5)

        plt.text(-1.25, 0, "SFG", bbox=dict(boxstyle='square', facecolor='lightblue', alpha=0), fontsize=16)
        plt.text(-0.25, -0.45, "Comp", bbox=dict(boxstyle='square', facecolor='lightblue', alpha=0), fontsize=16)
        plt.text(-1.1, 1.2, "AGN", bbox=dict(boxstyle='square', facecolor='lightblue', alpha=0), fontsize=16)

        plt.grid(alpha=0.3)
        plt.legend()
        plt.tight_layout()

        plt.savefig('RESULT_BPT_Diagram.png')
        plt.show()











