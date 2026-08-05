pro make_eosrhot,filein,fileout
    ;---------------------------------------------------------------------------
    ; 2014 ama51
    ; name:
    ;   make_eosrhot
    ; purpose:
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    table=load_eostab(filein)
    linear=0

    ; lnt of the table
    Nttab = table.netab
    lntmin = min(table.tab[*,*,0,2])
    lntmax = max(table.tab[*,*,0,2])
    lnttb = dindgen(nttab)/(nttab-1d0)*(lntmax-lntmin) + lntmin

    ; scaling factors
    dlnrtb = (table.lnrmax-table.lnrmin)/double(table.nrtab-1l)
    dlnttb = (lntmax-lntmin)/double(nttab-1l)

    ; find energies consistent with these temperatures and pressures
    energies=dblarr(nttab,table.nrtab)
    for ir=0l,table.nrtab-1l do begin
        tic
        for it=0l,nttab-1l do begin
            energies[it,ir]=lnemass_eostab(table,table.lnrtb[ir],lnttb[it],$
                linear=linear)
        endfor
        toc
    endfor

    ; make a new table
    tab_new = dblarr(nttab,table.nrtab,3,table.ntbvar)

    ; assign the variables and partial derivatives
    for iv=0l,table.ntbvar-1l do begin
        for ir=0l,table.nrtab-1l do begin
            for it=0l,nttab-1l do begin
                lnemass = energies[it,ir]
                lnrho = table.lnrtb[ir]
                dlnt_dlne_clnr = lookup_eostab(table,lnrho,lnemass,2,1,/quiet,$
                    linear=linear)
                dlnt_dlnr_clne = lookup_eostab(table,lnrho,lnemass,2,2,/quiet,$
                    linear=linear)
                ; triple product rule
                dlne_dlnr_clnt = -1d0*dlnt_dlnr_clne / dlnt_dlne_clnr

                ; treat k=2 separately
                if (iv eq 2) then begin
                    f = lnemass
                    df_dlnt_clnr = 1d0/dlnt_dlne_clnr
                    df_dlnr_clnt = dlne_dlnr_clnt 
                endif else begin
                    f = lookup_eostab(table,lnrho,lnemass,iv,0,/quiet,$
                        linear=linear)
                    df_dlne_clnr = lookup_eostab(table,lnrho,lnemass,iv,1,$
                        /quiet,linear=linear)
                    df_dlnr_clne = lookup_eostab(table,lnrho,lnemass,iv,2,$
                        /quiet,linear=linear)

                    df_dlnt_clnr = df_dlne_clnr / dlnt_dlne_clnr
                    df_dlnr_clnt = (df_dlne_clnr*dlne_dlnr_clnt) + df_dlnr_clne
                endelse
                ; scale the derivatives as per convention
                df_dlnt_clnr = df_dlnt_clnr * dlnttb
                df_dlnr_clnt = df_dlnr_clnt * dlnrtb
                tab_new[it,ir,0,iv] = f
                tab_new[it,ir,1,iv] = df_dlnt_clnr
                tab_new[it,ir,2,iv] = df_dlnr_clnt
            endfor
        endfor
    endfor

    ; write to file
    openw,lu1,fileout,/get_lun,/swap_if_little_endian,/f77
        ; write the dimensions of the arrays to follow.
        writeu, lu1, long(Nttab),long(table.nrtab),$
            long(table.ma),long(table.na),$
            long(table.ntbvar),long(table.nelem),$
            long(table.nxopt),long(table.nxrev)

        ; write the arrays of the header
        writeu, lu1, table.date,table.time,$
            float(table.lnrmin),float(table.lnrmax),$
            float(lntmin),float(lntmax),$
            float(table.ul),float(table.ur),float(table.ut),$
            table.iel,float(table.abund),float(table.arr)

        ; write the bulk of the table
	    writeu, lu1, float(tab_new)
    free_lun,lu1
end



