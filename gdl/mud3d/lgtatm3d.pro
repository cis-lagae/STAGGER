function lgtatm3d,atm3d,table,ross=ross,five=five,linear=linear
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; Name:
    ;   lgtstagg
    ; Purpose:
    ; Comments:
    ;---------------------------------------------------------------------------
    if n_elements(ross) eq 0 and n_elements(five) eq 0 then begin
        ross=1l
        five=0l
    endif
    if n_elements(ross) eq 0 then ross=0
    if n_elements(five) eq 0 then five=0

    if five ge 1l then indx=5l else indx=1l

    ; rosseland extinction is index=1
    ; 500nm extinction is indx=5
    lnrho=alog(atm3d.rho)
    lntemp=alog(atm3d.temp)
    lnx=reform(lookup_eostab(table,lnrho,lntemp,indx,0))
    z=-1d0*atm3d.z

    if atm3d.nx eq 1l and atm3d.ny eq 1l then begin
        lgt=alog10(get_tau(lnx,z,1d-10,linear=linear))
    endif else begin
        lgt=reform(dblarr(atm3d.nx,atm3d.ny,atm3d.nz))
        for iy=0,atm3d.ny-1 do begin
            for ix=0,atm3d.nx-1 do begin
                dum=reform(lnx[ix,iy,*])
                lgt[ix,iy,*]=alog10(get_tau(dum,z,1d-10,linear=linear))
            endfor
        endfor
    endelse
    return,lgt

end

