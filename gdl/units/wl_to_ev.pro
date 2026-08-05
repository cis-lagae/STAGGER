function wl_to_ev,wl
    ;---------------------------------------------------------------------------
    ; name:
    ;   wl_to_ev
    ; purpose:
    ;   convert wavelengths to energy differences
    ; comments:
    ;   wl in m
    ;---------------------------------------------------------------------------
    @const
    ev=(const.hh*const.cc)/(const.ee*wl)
    return,ev
end
