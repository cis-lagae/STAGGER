function is_real,input
    on_ioerror,false
    test=double(input)
    return,1
    false:return,-1
end
