function wl_to_cmm1,wl
    ;---------------------------------------------------------------------------
    ; name:
    ;   wl_to_cmm1
    ; purpose:
    ;   convert wavelengths to wavenumbers
    ; comments:
    ;   wl in m
    ;---------------------------------------------------------------------------
    @const
    wn=ev_to_cmm1(wl_to_ev(wl))
    return,wn
end
