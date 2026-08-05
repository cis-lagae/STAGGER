function is_uppercase,input
    upper=['A','B','C','D','E','F','G','H','I','J','K','L','M',$
        'N','O','P','Q','R','S','T','U','V','W','X','Y','Z']
    lower=strlowcase(upper)

    index=where(upper eq input,/null,count1)
    index=where(lower eq input,/null,count2)

    if (count1 eq 1l) then begin
        return,1
    endif else if (count1 eq 0l and count2 eq 1l) then begin
        return,0
    endif else stop
end
