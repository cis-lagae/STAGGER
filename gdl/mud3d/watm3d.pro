pro watm3d,atmos,atm3dfile,meshfile,wnh=wnh,wvturb=wvturb,ismhd=ismhd
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; name:
    ;   watm3d
    ; purpose:
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    if n_elements(wnh) eq 0l then wnh=0l
    if n_elements(wvturb) eq 0l then wvturb=0l
    if n_elements(ismhd) eq 0l then ismhd=0l
    
    ; mesh
    filename=meshfile
    openw, unit,filename,/get_lun
        printf,unit,atmos.nx
        printf,unit,atmos.x
        printf,unit,atmos.ny
        printf,unit,atmos.y
        printf,unit,atmos.nz
        printf,unit,atmos.z
    free_lun,unit

    ; snapshot
    filename=atm3dfile
    openw,unit,filename,/get_lun
        writeu,unit,float(atmos.nne)
        writeu,unit,float(atmos.temp)
        writeu,unit,float(atmos.vx)
        writeu,unit,float(atmos.vy)
        writeu,unit,float(atmos.vz)
        writeu,unit,float(atmos.rho)
        if wnh then writeu,unit,float(atmos.nh)
        if wvturb then writeu,unit,float(atmos.vturb)
        if ismhd then writeu,unit,float(atmos.bscal)
    free_lun,unit

end

