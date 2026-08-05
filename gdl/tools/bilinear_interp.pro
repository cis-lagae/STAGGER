function bilinear_interp,f,x0,y0,x,y,spline=spline,quad=quad,linear=linear,$
    extrap=extrap
    ;---------------------------------------------------------------------------
    ; 2015 ama51
    ; name:
    ;   bilinear_interp
    ; purpose:
    ;   interpolate f(x0,y0) to get f(x,y)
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
    nx=n_elements(x)
    ny=n_elements(y)

    if (nx0 eq 1l) then begin
        f2=dblarr(nx,ny)
        f1=f[0l,*]
        for ix=0l,nx-1l do begin
            f2[0l,*]=interpol_wrap(f1,y0,y,spline=spline,quad=quad,$
                linear=linear,extrap=extrap)
        endfor
        return,f2
    endif

    f1=dblarr(nx,ny0)
    f2=dblarr(nx,ny)
    for iy0=0l,ny0-1l do f1[*,iy0]=interpol_wrap(f[*,iy0],x0,x,$
        spline=spline,quad=quad,linear=linear,extrap=extrap)
    for ix=0l,nx-1l do f2[ix,*]=interpol_wrap(reform(f1[ix,*]),y0,y,$
        spline=spline,quad=quad,linear=linear,extrap=extrap)

    return,f2
end
