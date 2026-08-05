function trilinear_interp,f,x0,y0,z0,x,y,z
    ;---------------------------------------------------------------------------
    ; 2015 ama51
    ; name:
    ;   trilinear_interp
    ; purpose:
    ;   interpolate f(x0,y0,z0) to get f(x,y,z)
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------

    nx0=n_elements(x0)
    ny0=n_elements(y0)
    nz0=n_elements(z0)
    nx=n_elements(x)
    ny=n_elements(y)
    nz=n_elements(z)

    f2=dblarr(nz0,nx,ny)
    f3=dblarr(nx,ny,nz)
    for iz0=0l,nz0-1l do begin
        f1=reform(f[*,*,iz0])
        f2[iz0,*,*]=bilinear_interp(f1,x0,y0,x,y)
    endfor

    for ix=0l,nx-1l do begin
        for iy=0l,ny-1l do begin
            f1=reform(f2[*,ix,iy])
            f3[ix,iy,*]=interpol_wrap(f1,z0,z,/linear)
        endfor
    endfor

    return,f3
end
