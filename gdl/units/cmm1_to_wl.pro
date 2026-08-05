function cmm1_to_wl,wn
    ;---------------------------------------------------------------------------
    ; name:
    ;   cmm1_to_wl
    ; purpose:
    ;   convert wavenumbers to wavelengths
    ; comments:
    ;   wl in m
    ;---------------------------------------------------------------------------
    @const
    wl=ev_to_wl(cmm1_to_ev(wn))
    return,wl
end
