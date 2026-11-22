module Herschel

export about, diam2H, H2diam, diam2p, d1d2, Tss, flux_stm, flux_neatm, jy2w, w2jy, pv2A, B, ellipsoid_Δmag

"""
# Constants in software von Delbo
// some natural constants in SI-units

const double h=6.6260755e-34;  // Js
const double c=2.99792458e8;   // m/s
const double k=1.380658e-23;   // J/K
const double solar=1367;       // W/m^2 // Thuillier et al. (2004)
const double sigma=5.67e-8;    // W/m^2/K^4
const double AU=149597870.691; // AU->km
const double degrees=3.14159265358979/180.;  //degrees->rad

// derived constants in practical units

const double solar_over_stefan_boltzmann=solar/sigma; // in K^4
const double hck=1e6*h*c/k;    // mu*K
const double hc2=1e24*h*c*c;   // in W/(m^2 mu)*(mu)^5
// note: will be divided by lambda^5 (in mu)
"""


# Global constants
const c = 299792458             # Speed of light (m s⁻¹)
const h = 6.62607015e-34        # Planck constant (J s). Src: NIST (2018 CODATA)
const k = 1.380649e-23          # Boltzmann constant(J K⁻¹). Src: NIST (2018 CODATA)
const σ = 5.670374419e-8        # Stefan-Boltzmann constant (W m⁻² K⁻⁴). Src: NIST (2018 CODATA)
const S0 = 1361                 # Solar constant at 1 au (W m⁻²). Src: IAU 2015 Res. B3
#const D0 = 1329                 # Old default value given in literature
const D0 = 1330                 # Slightly more modern value
const aum = 1.49597870700e11    # 1 au (m)

const c1 = 1.191042e8           # 2π h c² (W / m² )
const c2 = 1.4387752e4          # h c / k


about() = print("Radiometry of Small Solar System Bodies (STM,NEATM)")


"""
Calculate the maximum lightcurve amplitude (mag) of a triaxial ellipsoid for a specific aspect angle ψ (rad)
"""
function ellipsoid_Δmag(a,b,c,ψ=pi/2)

    h1 = (1 - cos(ψ)^2) * (a^2/b^2 - 1)
    h2 =  1 + cos(ψ)^2  * (a^2/c^2 - 1)

    D = h1 / h2

    return 1.25 * log10(1 + D)
end


"""
The flux (monochromatic flux density) of an astronomical source, in the medium infrared, is measured in W/m^2/µm.
An equivalent unit is Jansky (Jy). This functions convertes fluxes from (SI) W/m^2/µm to Jansky and vice versa.
"""
w2jy(fw,λ) = fw * λ * λ * 0.33357e12
jy2w(fj,λ) = fj / λ / λ / 0.33357e12


# Convert H,p (same band, usually: V) to D (km) and vice versa
H2diam(H,p=0.15,D0=1330) = D0 / sqrt(p) * 10^(-H/5)
diam2H(D,p=0.15,D0=1330) = -5*log10(sqrt(p)/D0*D)
diam2p(D,H,D0=1330) = (D0/D * 10^(-H/5))^2

"""
Return size D1,D2 of two components (like primary and one satellite) when the mag. difference is given (dmag) 
and the whole system eff. diameter D12 (e.g. from unresolved thermal observation(s)).
"""
function d1d2(d12,dmag)
    d1 = sqrt(d12^2 / (1 + 1 / (10^(dmag/5))^2))
    d2 = sqrt(d12^2 - d1^2)
    return d1,d2
end

"""
Phase integral q, Bond albedo A from pv, and the maximum (sub-solar) temperature Tss
"""
q(G=0.15) = 0.29 + 0.684*G

pv2A(pv,G=0.15) = pv*q(G)

Tss(r,A,η=1.0,ϵ=0.9) = (S0*(1-A) / (η*σ*ϵ*r^2))^0.25

"""
Tss1361(r,A,η=1.0,ϵ=0.9) = (1361*(1-A) / (η*σ*ϵ*r^2))^0.25
Tss1366(r,A,η=1.0,ϵ=0.9) = (1366*(1-A) / (η*σ*ϵ*r^2))^0.25
Tss1373(r,A,η=1.0,ϵ=0.9) = (1373*(1-A) / (η*σ*ϵ*r^2))^0.25
"""


"""
    Planck radiation function B(λ,T). Returns the spectral radiance (W/m²/sr/µm)

"""
B(λ,T) = c1 / (λ^5 * (exp(c2/(λ*T)) - 1))


"""
Compute flux F(λ) using STM

Input : diameter (km), geometric visible albedo p, heliocentric distance r (au), geocentric distance Δ (au),
        and phase angle α (deg), beaming factor η.
Output: 1st column: wavelength (µm), second column: flux (Jy)
"""
function flux_stm(D,pv,r,Δ,α,η=1.2)

end


"""
Compute flux F(λ) using NEATM

Input : diameter (km), geometric visible albedo p, eta value, heliocentric distance r (au), geocentric distance Δ (au),
        and phase angle α (deg), beaming factor η.
Output: 1st column: wavelength (µm), second column: flux (Jy)
"""
function flux_neatm(D,pv,r,Δ,α,η=1.2)

end


end # module
