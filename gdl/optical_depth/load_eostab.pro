function load_eostab,filename,quiet=quiet,swap=swap
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; name:
    ;   load_eostab
    ; purpose:
    ;   load a table of Stagger EOS and opacity quantities 
    ;   to be used with a Multi3D atmosphere
    ; comments:
    ;   based on the eostab routine in the Stagger library
    ;   description from said routine:  
    ;
    ;       The bulk of the table, contained in 'tab', is organized as an 
    ;       Netab*Nrtab*3*Ntbvar array of the Ntbvar variables; 
    ;       lnPtot, ln\kap_Ross, lnT, ln\kap_Planck,ln\kap_5000, 
    ;       and arranged as; the variable, 
    ;       and derivatives w.r.t. lnee, and ln\rho.
    ;
    ;       All table entries are functions of lnee and lnrho which are both
    ;       equidistant grids, with extent and resolution as given in 
    ;       the header.
    ;
    ;       All units of quantities in the table are simulation units, as given
    ;       by ul(length), ur(density) and ut(time) w.r.t. cgs-units.
    ;---------------------------------------------------------------------------
    eosname=filename
    if (n_elements(swap) eq 0l) then swap=1l

    ;openr,lun,filename,/GET_LUN,/SWAP_IF_LITTLE_ENDIAN,/F77
    openr,lun,filename,/GET_LUN,/F77,swap_endian=swap
        ; Declare all (long) integers before reading
        Netab=0L
        Nrtab=0L
        Ma=0L
        Na=0L
        Ntbvar=0L
        Nelem=0L
        Nxopt=lonarr(20)
        Nxrev=Nxopt

        ; Read the dimensions of the arrays to follow.
        readu, lun, Netab,Nrtab,Ma,Na,Ntbvar,Nelem,Nxopt,Nxrev

        ; Dimension the arrays
	    ul = 0e0 
        ur = ul 
        ut = ul
        arr = fltarr(Ma,Na)
        iel = replicate("    ",Nelem)
        abund = fltarr(Nelem)
        date = "        " 
        time = date
        tab = fltarr(Netab,Nrtab,3,Ntbvar)
        lnemin = 0e0
        lnemax = 0e0
        lnrmin = 0e0
        lnrmax = 0e0

        ; Read the arrays of the header
        readu, lun, date,time,lnrmin,lnrmax,lnemin,lnemax,ul,ur,ut,iel,abund,arr

        ; Read the bulk of the table, one wavelength/bin at a time
	    readu, lun, tab

    free_lun, lun ; close table

    ; cast to double precision
	ul = double(ul) 
	ur = double(ur) 
	ut = double(ut) 
    arr = double(arr)
    abund = double(abund)
    tab = double(tab)
    lnemin = double(lnemin)
    lnemax = double(lnemax)
    lnrmin = double(lnrmin)
    lnrmax = double(lnrmax)

    ; lne and ln\rho of the table
    lnetb = dindgen(Netab)/(Netab-1d0)*(lnemax-lnemin) + lnemin
    lnrtb = dindgen(Nrtab)/(Nrtab-1d0)*(lnrmax-lnrmin) + lnrmin

    ; Diagnostic output
	if (NOT KEYWORD_SET(QUIET)) then begin
		print, " Loaded "+filename+" computed on "+date+" at "+time+"."
		print, " This is an EOS/opacity table with "+$
				string(Ntbvar,form='(I0)')+" entries."
	endif

    ; Unit conversions
    if (NOT KEYWORD_SET(QUIET)) then print, " Using cgs units."
    uur = 1d0 
    uul = 1d0 
    uut = 1d0

    ; Conversion factors for converting from table to simulation units.
	ulnr = alog(ur/uur) 
    ulne = 2d0*alog((ul/uul)/(ut/uut))
    ulnP = ulnr + ulne 
    ulnabs = alog(uul/ul)
	ikp = [1L, Ntbvar-[2L,1L]]
    if (abs(ulnr) GT 1d-3) then begin
        lnrtb = lnrtb + ulnr 
        lnrmin=lnrmin+ulnr 
        lnrmax=lnrmax+ulnr
    endif
    if (abs(ulne) GT 1d-3) then begin
		lnetb = lnetb + ulne 
        lnemin=lnemin+ulne 
        lnemax=lnemax+ulne
    endif
	if (abs(ulnP)   GT 1d-3) then tab(*,*,0,0)   = tab(*,*,0,0)   + ulnP
	if (abs(ulnabs) GT 1d-3) then tab(*,*,0,ikp) = tab(*,*,0,ikp) + ulnabs

    ; Reset the table unit conversion factor
	ur = uur 
    ul = uul 
    ut = uut

    dlnrtb=(lnrmax-lnrmin)/double(Nrtab-1)
	dlnetb=(lnemax-lnemin)/double(Netab-1)

    ; table struct
    table={ eosname:eosname, $
        netab:netab, nrtab:nrtab, ma:ma, na:na, ntbvar:ntbvar,$
        nelem:nelem, nxopt:nxopt, nxrev:nxrev, date:date, time:time, $
        lnrmin:lnrmin, lnrmax:lnrmax, lnemin:lnemin, lnemax:lnemax, $
        ul:ul, ur:ur, ut:ut, iel:iel, abund:abund, arr:arr,$
        tab:tab, lnetb:lnetb, lnrtb:lnrtb, dlnetb:dlnetb, dlnrtb:dlnrtb }

    return,table

end

