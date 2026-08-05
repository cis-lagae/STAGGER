function lookup_eostab,table,lnrho,lne,j,i,$
    status=status,quiet=quiet,linear=linear
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; name:
    ;   lookup_eostab
    ; purpose:
    ;   extract information from a Stagger EOS table
    ;   using linear interpolation
    ;   to be used with a Multi3D atmosphere
    ; comments:
    ;   based on the lookup_eos routine in the Stagger library
    ;    lnrho:      ln(density) in table units (cf. ur in common ceostab).
    ;    lne:        ln(internal energy per mass/[sim]).
    ;    j:          index of variable: 0=lnPtot, 1=ln\kap_Ross, 2=lnT,
    ;                3=ln\kap_Planck, 4=ln\kap_5000.
    ;    i:          derivative index; 0=f, 1=df/dlne, 2=df/dlnrho
    ;    status:     Is >0 when extrapolations were needed.
    ;    LINEAR:     Set this keyword to perform linear interpolation when i=0.
    ;    QUIET:      Set this keyword to suppress warnings of extrapolations.
    ;---------------------------------------------------------------------------
    if (not keyword_set(j)) then j=0
    if (not keyword_set(i)) then i=0

	if KEYWORD_SET(LINEAR) then ii=i  else ii=0
	tb=table.tab(*,*,ii,j)

    ;  Density index
	ri=(lnrho-table.lnrmin)/table.dlnrtb
	ir=((long(ri) > 0) < (table.Nrtab-2))
	py=ri-ir
	qy=1d0-py

	pymax=max(py,imaxp)
	qymax=max(qy,imaxq)

    ;  extrapolation?
	status=0
	if (pymax GT 1.) then begin
		status=status+1
		if (NOT KEYWORD_SET(QUIET)) then $
			print,lnrho(imaxp),lne(imaxp),pymax,qy(imaxp), $
				form='("WARNING: lnr-extrapolation: lnrho,lne,pymax,qy=",4f8.3)'
	endif
	if (qymax GT 1.) then begin
		status=status+1
		if (NOT KEYWORD_SET(QUIET)) then $
			print,lnrho(imaxq),lne(imaxq),py(imaxq),qymax, $
				form='("WARNING: lnr-extrapolation: lnrho,lne,py,qymax=",4f8.3)'
	endif

    ;  Energy index
	ei=(lne-table.lnemin)/table.dlnetb
	ie=((long(ei) > 0) < (table.Netab-2))
	px=ei-ie
	qx=1d0-px

	pxmax=max(px,imaxp)
	qxmax=max(qx,imaxq)

    ;  extrapolation?
	if (pxmax GT 1) then begin
		status=status+1
		if (NOT KEYWORD_SET(QUIET)) then $
			print,lnrho(imaxp),lne(imaxp),pxmax,qx(imaxp), $
				form='("WARNING: lne-extrapolation: lnrho,lne,pxmax,qx=",4f8.3)'
	endif
	if (qxmax GT 1) then begin
		status=status+1
		if (NOT KEYWORD_SET(QUIET)) then $
			print,lnrho(imaxq),lnrho(imaxq),px(imaxq),qxmax, $
				form='("WARNING: lne-extrapolation: lnrho,lne,px,qxmax=",4f8.3)'
	endif
	if (NOT KEYWORD_SET(LINEAR)) then begin
		tbx=table.tab(*,*,1,j)
		tby=table.tab(*,*,2,j)
        ; x-terms
		pxqx=px*qx
		dfx1=tb(ie+1,ir)-tb(ie,ir)
		dfx2=tb(ie+1,ir+1)-tb(ie,ir+1)
        ; y-terms
		pyqy=py*qy
		dfy1=tb(ie,ir+1)-tb(ie,ir)
		dfy2=tb(ie+1,ir+1)-tb(ie+1,ir)
	endif

    ;  Perform the interpolation
	if (NOT KEYWORD_SET(LINEAR)) then begin
		case i of
			0: begin
				tabvar = $
			   qx * (qy * (tb (ie  , ir  )               $
				  +	pxqx* (tbx(ie  , ir  ) - dfx1)       $
				  +	pyqy* (tby(ie  , ir  ) - dfy1) )     $
				  +	 py * (tb (ie  , ir+1)               $
				  +	pxqx* (tbx(ie  , ir+1) - dfx2)       $
				  -	pyqy* (tby(ie  , ir+1) - dfy1) ) )   $
			 + px * (py * (tb (ie+1, ir+1)               $
				  -	pxqx* (tbx(ie+1, ir+1) - dfx2)       $
				  -	pyqy* (tby(ie+1, ir+1) - dfy2) )     $
				  +	 qy * (tb (ie+1, ir  )               $
				  -	pxqx* (tbx(ie+1, ir  ) - dfx1)       $
				  +	pyqy* (tby(ie+1, ir  ) - dfy2) ) )
			   end
			1: begin;		(dlnP/dlne)_rho		d/dx
				if not keyword_set(quiet) then print, "Computing lne-derivatives"
				tabvar = $
               qy * (   - (tb (ie  , ir  )       ) +     $
        (qx*qx-2d*pxqx) * (tbx(ie  , ir  ) - dfx1) +     $
                (-pyqy) * (tby(ie  , ir  ) - dfy1) +     $
                          (tb (ie+1, ir  )       ) +     $
        (px*px-2d*pxqx) * (tbx(ie+1, ir  ) - dfx1) +     $
                  pyqy  * (tby(ie+1, ir  ) - dfy2) ) +   $
               py * (     (tb (ie+1, ir+1)       ) +     $
        (px*px-2d*pxqx) * (tbx(ie+1, ir+1) - dfx2) +     $
                (-pyqy) * (tby(ie+1, ir+1) - dfy2) -     $
                          (tb (ie  , ir+1)       ) +     $
        (qx*qx-2d*pxqx) * (tbx(ie  , ir+1) - dfx2) +     $
                  pyqy  * (tby(ie  , ir+1) - dfy1) )
			   end
			2: begin;		(dlnP/dlnr)_ee		d/dy
				if not keyword_set(quiet) then print, "Computing lnr-derivatives"
				tabvar = $
			   qx * (   - (tb (ie  , ir  )       ) +     $
                (-pxqx) * (tbx(ie  , ir  ) - dfx1) +     $
        (qy*qy-2d*pyqy) * (tby(ie  , ir  ) - dfy1) +     $
                          (tb (ie  , ir+1)       ) +     $
                  pxqx  * (tbx(ie  , ir+1) - dfx2) +     $
        (py*py-2d*pyqy) * (tby(ie  , ir+1) - dfy1) ) +   $
               px * (   - (tb (ie+1, ir  )       ) +     $
                  pxqx  * (tbx(ie+1, ir  ) - dfx1) +     $
        (qy*qy-2d*pyqy) * (tby(ie+1, ir  ) - dfy2) +     $
                          (tb (ie+1, ir+1)       ) +     $
                (-pxqx) * (tbx(ie+1, ir+1) - dfx2) +     $
        (py*py-2d*pyqy) * (tby(ie+1, ir+1) - dfy2) )
			   end
			else: begin
				print, "WARNING: Calling lookup_eos with i=",i, $
							" Doesn't make sense. Should be i=[0,1,2]"
				print, "      Bailing out!"
				return,0
			   end
		endcase
    endif else begin
		tabvar = qy * (qx * tb(ie  , ir  ) + px * tb(ie+1, ir  ) ) + $
				 py * (px * tb(ie+1, ir+1) + qx * tb(ie  , ir+1) )
	endelse

    ;  The table contains derivatives multiplied by the grid-spacing, e.g.,
    ;     (dlnP/dlne)*\Del(lne)  - this is what's needed for the interpolations.
    ;  Divide by \Del(lne) and \Del(lnrho), respectively, to get the proper
    ;  thermodynamic derivatives.
	if (i EQ 1) then tabvar=tabvar/table.dlnetb
	if (i EQ 2) then tabvar=tabvar/table.dlnrtb

	return, tabvar
end

