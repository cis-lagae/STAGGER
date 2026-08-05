function cmm1_to_ev,ev
    ;---------------------------------------------------------------------------
    ; name:
    ;   cmm1_to_ev
    ; purpose:
    ;   convert energies from cm^{-1} to eV
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    @const
    cmm1=ev*const.hh*const.cc/const.ee*1d2
    return,cmm1
end
