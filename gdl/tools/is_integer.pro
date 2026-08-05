function is_integer,input
    on_ioerror,false
    test=long(input)
    return,1
    false:return,0
end
