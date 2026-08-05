function ratm3d,atm3d_in,mesh_in,rnh=rnh,rvturb=rvturb,swap=swap,$
    ismhd=ismhd
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; name:
    ;   ratm3d
    ; purpose:
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    if (n_elements(rnh) eq 0) then rnh=0
    if (n_elements(rvturb) eq 0) then rvturb=0
    if (n_elements(ismhd) eq 0) then ismhd=0

    if (n_elements(mesh_in) eq 0) then begin
        mesh='mesh.'+atm3d_in
        atm3d='atm3d.'+atm3d_in
    endif else begin
        mesh=mesh_in
        atm3d=atm3d_in
    endelse
    
    ; mesh
    openr,unit,mesh,/get_lun
        nx=0l
        ny=0l
        nz=0l

        readf,unit,nx
        x=dblarr(nx)
        readf,unit,x

        readf,unit,ny 
        y=dblarr(ny)
        readf,unit,y

        readf,unit,nz 
        z=dblarr(nz)
        readf,unit,z

    free_lun,unit

    ; snapshot
    openr,unit,atm3d,swap_endian=swap,/get_lun
        status=fstat(unit)
        nne =fltarr(nx,ny,nz)
        temp=fltarr(nx,ny,nz)
        vx=fltarr(nx,ny,nz)
        vy=fltarr(nx,ny,nz)
        vz=fltarr(nx,ny,nz)
        rho=fltarr(nx,ny,nz)
        readu,unit,nne
        readu,unit,temp
        readu,unit,vx
        readu,unit,vy
        readu,unit,vz
        readu,unit,rho
        if (rnh) then begin
            nh=fltarr(nx,ny,nz,6)
            readu,unit,nh
        endif else begin
            nh=-1
        endelse
        if (rvturb) then begin 
            vturb=fltarr(nx,ny,nz)
            readu,unit,vturb
        endif else begin
            vturb=-1
        endelse
        if (ismhd) then begin
            bscal=fltarr(nx,ny,nz)
            readu,unit,bscal
        endif else begin
            bscal=-1
        endelse
    free_lun,unit

    ; atm3d struct
    atm3d = { nx:nx, x:x, ny:ny, y:y, nz:nz, z:z, $
        nne:double(nne), temp:double(temp), $
        vx:double(vx), vy:double(vy), vz:double(vz), $
        rho:double(rho), nh:double(nh), vturb:double(vturb) ,$
        bscal:double(bscal)}

    return,atm3d

end

