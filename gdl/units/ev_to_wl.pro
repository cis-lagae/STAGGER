function ev_to_wl,ev
    ;---------------------------------------------------------------------------
    ; name:
    ;   ev_to_Wl
    ; purpose:
    ;   convert energy differences to wavelengths
    ; comments:
    ;   wl in m
    ;---------------------------------------------------------------------------
    @const
    wl=const.hh*const.cc/(const.ee*ev)
    return,wl
end
