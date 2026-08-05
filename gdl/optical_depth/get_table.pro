function get_table,feh,rhoe=rhoe,rhot=rhot,quiet=quiet,ags05=ags05,$
    agss09=agss09
    ;---------------------------------------------------------------------------
    ; 2015 ama51
    ; name:
    ;   get_table
    ; purpose:
    ;   finds appropriate table
    ; comments:
    ;   none yet
    ;---------------------------------------------------------------------------
    if (n_elements(rhoe) eq 0) then rhoe=0l
    if (n_elements(rhot) eq 0) then rhot=0l
    if (n_elements(ags05) eq 0) then ags05=0l
    if (n_elements(agss09) eq 0) then agss09=0l

    if (rhoe eq 0l and rhot eq 0l) then rhoe=1l
    if (ags05 eq 0l and agss09 eq 0l) then agss09=1l

    if (ags05) then tag='AGS05'
    if (agss09) then tag='AGSS09'

    if (rhoe eq 1l) then begin
        ;root='/short/xa2/aaa100/stellardata/table/EOSrhoe_'+tag
        root='/Users/ama51/stellardata/table/EOSrhoe_'+tag
    endif else begin
        ;root='/short/xa2/aaa100/stellardata/table/EOSrhot_'+tag
        root='/Users/ama51/stellardata/table/EOSrhot_'+tag
    endelse

    if (ags05) then begin
        tablename=root+['+0.00','-1.00a','-2.00a','-3.00a','-4.00a']+'.tab'
        feh_avail=[0d,-1d,-2d,-3d,-4d]
    endif

    if (agss09) then begin
        tablename=root+['+0.50','+0.00','-0.50','-1.00a','-1.50a',$
            '-2.00a','-2.50a','-3.00a','-3.50a','-4.00a']+'.tab'
        feh_avail=[0.5d,0d,-0.5d,-1d,-1.5d,-2d,-2.5d,-3d,-3.5d,-4d]
    endif
    dum=min(abs(feh-feh_avail),indx)
    if abs(dum) gt 1d-4 then stop
    table=load_eostab(tablename[indx],quiet=quiet)
    return,table
end

