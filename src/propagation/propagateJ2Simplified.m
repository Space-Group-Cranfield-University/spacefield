function kep_next = propagateJ2Simplified(dt, n, kep_prev, CONST)
    arguments
        dt
        n
        kep_prev
        CONST = initializeAstronomicalConstants
    end
    kep_next = kep_prev;
    M_prev = convertAnomalyv2M(kep_prev(end), kep_prev(2));
    M_next = mod(M_prev + n * dt, 2*pi);
    kep_next(end) = convertAnomalyM2v(M_next, kep_prev(2));
    kep_next(4) = mod( kep_next(4) + getRaanRateJ2(kep_prev, CONST) * dt, 2*pi);
    kep_next(5) = mod( kep_next(5) + getAopRateJ2(kep_prev, CONST) * dt, 2*pi);
end