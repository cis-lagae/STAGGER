function ev_to_cmm1,cmm1
    ;---------------------------------------------------------------------------
    ; name:
    ;   ev_to_cmm1
    ; purpose:
    ;   convert energies from eV to cm^{-1}
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    @const
    ev=cmm1*const.ee/(const.hh*const.cc)*1d-2
    return,ev
end
