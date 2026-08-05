;+
; NAME:
;	TRAPEZ
;
; PURPOSE:
;	This function performs trapezoidal integration.
;
; CATEGORY:
;	Multi
;
; CALLING SEQUENCE:
; 
;	Result = TRAPEZ(X, Y)
;
; INPUTS:
;	X:	X-array
;
;	Y:	Y-array
;
; OUTPUTS:
;	This function returns the integral Y*dx
;
; MODIFICATION HISTORY:
; 	Written by:	Mats Carlsson
;   ama51: double precision
;-
function trapez,x0,y0

n=n_elements(x0)

if (n eq 1) then return,y0

x=dblarr(n)+x0
y=dblarr(n)+y0
integrand=(y+shift(y,-1))*(shift(x,-1)-x)
return,total(integrand(0:n-2),/double)*0.5d0

end




