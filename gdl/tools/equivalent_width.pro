function get_model,param,wl
    dwl_dop=param[0]*param[4]
    a=param[1]
    wl0=param[2]*param[5]
    stretchf=param[3] 

    u=(wl-wl0)/dwl_dop
    h=voigt(a,u)

    model=1d0-h*stretchf
    return,model
end

function model,param,wl=wl,flux=flux
    model=get_model(param,wl)
    deviate=model-flux
    return,deviate
end

function equivalent_width,fnorm,lambda,$
    unsorted=unsorted,lmin=lmin,lmax=lmax,$
    gaussf=gaussf,xfit=xfit,yfit=yfit,voigtf=voigtf
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; name:
    ;   equivalent_width
    ; purpose:
    ;   calculates the equivalent width of the normalised profile fnorm[lambda]
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    ;if (n_elements(trapezoidal) eq 0) then trapezoidal=0
    if (n_elements(unsorted) eq 0) then unsorted=0
    if (n_elements(gaussf) eq 0) then gaussf=0
    if (n_elements(voigtf) eq 0) then voigtf=0

    l=lambda
    f=fnorm
    if (l[0] gt l[-1]) then unsorted=1

    ; sort if necessary
    if (unsorted) then begin
        sortl=sort(l)
        l=l[sortl]
        f=f[sortl]
    endif

    ; truncate if requested
    if (n_elements(lmin) gt 0 and n_elements(lmax) gt 0) then begin
        sl=where(l gt lmin and l lt lmax,nsl,/null)
        if nsl le 1l then return,-1d30
        newl=dblarr(nsl+2)
        newf=dblarr(nsl+2)
        newl[0]=lmin
        newl[-1]=lmax
        newl[1:-2]=l[sl]
        newf[0]=interpol(f,l,lmin)
        newf[-1]=interpol(f,l,lmax)
        newf[1:-2]=f[sl]
        l=newl
        f=newf
    endif else if (n_elements(lmin) gt 0) then begin
        sl=where(l gt lmin,nsl,/null)
        newl=dblarr(nsl+1)
        newf=dblarr(nsl+1)
        newl[0]=lmin
        newl[1:-1]=l[sl]
        newf[0]=interpol(f,l,lmin)
        newf[1:-1]=f[sl]
        l=newl
        f=newf
    endif else if (n_elements(lmax) gt 0) then begin
        sl=where(l lt lmax,nsl,/null)
        newl=dblarr(nsl+1)
        newf=dblarr(nsl+1)
        newl[-1]=lmax
        newl[0:-2]=l[sl]
        newf[-1]=interpol(f,l,lmax)
        newf[0:-2]=f[sl]
        l=newl
        f=newf
    endif 

    if (gaussf) then begin
        sqrt2pi=2.506628274631000d0
        ; fit a gaussian
        a0=1d0-min(f,il)
        a1=l[il]
        a2=(l[-1]-l[0])/l[il]*1d1
        fit=1d0-gaussfit(l,1d0-f,a,nterms=3,estimates=[a0,a1,a2])
        xfit=l
        yfit=fit
        eqw=a[0]*a[2]*sqrt2pi
        return,eqw
    endif

    if (voigtf) then begin
        ; fit a voigt function
        amplitude=max(1d0-f,il)
        wl=l*1d-9
        wl0_nom=wl[il]

        ; fwhm
        dum=min((1d0-f)-0.5d*amplitude,/abs,indx)
        fwhm=2d*abs(wl[indx]-wl0_nom)
        dwl_dop_gauss=fwhm/(2d*alog(2d))

        nparam=6l
        param=dblarr(nparam) 
        ; 0 dwl_dop / dwl_dop_gauss
        ; 1 a
        ; 2 wl0 / wl0_nom
        ; 3 stretch 
        ; 4 dwl_dop_gauss (fixed)
        ; 5 wl0_nom (fixed)

        param[0]=1d
        param[1]=0.05d
        param[2]=1d
        param[3]=1d
        param[4]=dwl_dop_gauss
        param[5]=wl0_nom

        dum={limited:[1,1],limits:[0d,0d],fixed:0}
        parinfo=replicate(dum,nparam)
        parinfo[0].limits=[1d-2,1d2]
        parinfo[1].limits=[0d,1d] 
        parinfo[2].limits=[0.95d,1.05d]
        parinfo[3].limits=[1d-2,1d2]
        parinfo[4].limited=[0,0]
        parinfo[5].limited=[0,0]
        parinfo[4].fixed=1
        parinfo[5].fixed=1

        functargs={wl:wl,flux:f}
        quiet=1l
        fit_param=MPFIT('model',param,FUNCTARGS=functargs,$
            QUIET=quiet,STATUS=status,PARINFO=parinfo,ERRMSG=errmsg)

        ;if (status eq 5 or status lt 1) then print,'Voigt error'
        ;print,fit_param

        dwl=abs(wl[-1]-wl[0])/1000d
        minwl=wl[0]-dwl*reverse(1d0+indgen(10000l,/double))
        maxwl=wl[-1]+dwl*(1d0+indgen(10000l,/double))
        wl=[minwl,wl,maxwl]

        fit=get_model(fit_param,wl)
        l=wl*1d9
        f=fit
        xfit=l
        yfit=f
    endif

    eqw=trapez(l,1d0-f)
    return,eqw ; in the same units as lambda

end

