function trilinear_interp,f,x0,y0,z0,x,y,z,spline=spline,quad=quad,$
    linear=linear
    ;---------------------------------------------------------------------------
    ; 2015 ama51
    ; name:
    ;   trilinear_interp
    ; purpose:
    ;   interpolate f(x0,y0,z0) to get f(x,y,z)
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    if n_elements(spline) gt 0l then begin
        if spline ge 1l then spline=1l else spline=0l
    endif else spline=0l
    if n_elements(quad) gt 0l then begin
        if quad ge 1l then quad=1l else quad=0l
    endif else quad=0l
    if n_elements(linear) gt 0l then begin
        if linear ge 1l then linear=1l else linear=0l
    endif else linear=1l


    nx0=n_elements(x0)
    ny0=n_elements(y0)
    nz0=n_elements(z0)

    f2=dblarr(nz0)
    for iz0=0l,nz0-1l do begin
        f1=reform(f[*,*,iz0])
        f2[iz0]=bilinear_interp(f1,x0,y0,x,y,spline=spline,quad=quad,$
            linear=linear)
    endfor

    f3=interpol_wrap(f2,z0,z,spline=spline,quad=quad,linear=linear)

    return,f3
end
