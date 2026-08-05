function lnemass_eostab,table,lnrho,lntemp,linear=linear
    ;---------------------------------------------------------------------------
    ; name:
    ;   energy_eostab
    ; purpose:
    ;   to compute, by iterative correction, lnemass 
    ;   consistent with lntemp and lnrho 
    ; comments:
    ;   based on aake's tmake_eos
    ;---------------------------------------------------------------------------

    itmax1=5
    itmax2=99
    eps=1d-6
    lnemass=0.5d*(table.lnemax+table.lnemin)
    for it=0l,itmax2-1l do begin
        lntemp1=lookup_eostab(table,lnrho,lnemass,2,0,/quiet,linear=linear)
        dlntemp1_dlnemass=lookup_eostab(table,lnrho,lnemass,2,1,/quiet,$
            linear=linear)

        dlnemass=(lntemp-lntemp1)/dlntemp1_dlnemass
        dlnemass=dlnemass/(1d0+abs(dlnemass))

        case it/itmax1 of
            0:lnemass=lnemass+dlnemass
            else:lnemass=lnemass+0.8d*dlnemass
        endcase

        err=abs(exp(lntemp1)/exp(lntemp)-1d0)
        if (err lt eps) then break
    endfor
    ;if (it eq itmax2) then stop
    ;if (it eq itmax2) then print,err
    return,lnemass
end

