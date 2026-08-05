function get_tau,lnx,z,taumin,linear=linear
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; name:
    ;   get_tau
    ; purpose:
    ;   computes the integral of dtau = x * dz
    ;   z is the depth
    ;   x is the extinction
    ; comments:
    ;   based on the Stagger library routine
    ;---------------------------------------------------------------------------
    if (n_elements(linear) eq 0) then linear=0

    eps=1d-14
    nz=n_elements(z)
    dtau=dblarr(nz)
    tau=dblarr(nz)
    if (not linear) then begin
        dlnx=dblarr(nz)
        dlnx[0]=2d*(lnx[1]-lnx[0])
        dlnx[-1]=2d*(lnx[-1]-lnx[-2])
        for iz=1,nz-2 do dlnx[iz]=lnx[iz+1]-lnx[iz-1]
        dtau[0]=exp(lnx[0])*(z[1]-z[0])
        for iz=1,nz-1 do begin
            dz=z[iz]-z[iz-1]
            dtau[iz]=dz * $
                ((exp(lnx[iz-1])*0.5d*(1d0+1d0/12d0*dlnx[iz-1]))>eps + $
                (exp(lnx[iz])*0.5d0*(1d0-1d0/12d0*dlnx[iz]))>eps )
        endfor
    endif else begin
        dtau[0]=0.5d*exp(lnx[0])*(z[1]-z[0])
        for iz=1,nz-1 do begin
            dz=z[iz]-z[iz-1]
            dtau[iz]=0.5d*(exp(lnx[iz-1])+exp(lnx[iz]))*dz
        endfor
    endelse

    tau[0]=taumin+dtau[0]
    for iz=1,nz-1 do tau[iz]=tau[iz-1]+dtau[iz]
  
    return,tau
end
