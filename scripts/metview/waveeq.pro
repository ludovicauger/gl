FUNCTION Kelvin, k, h
  pi = ACOS(-1.)
  g = 846720.^2. ;* 846720^2 meter per day^2 = 9.8 ms-2
  L = 6400E3*2.*pi ;* Equatorial circumference
  kunit = 0.5*L*(2.*pi) ;* unit of wavenumber
RETURN, FLOAT(k)*SQRT(g*h)/kunit
END

FUNCTION RossbyG, k, h, n, NZERO_NEGATIVE=nzero_negative
  pi = ACOS(-1.)

  Omega = 2.*pi  ;* Earth rotation (rad/day)
  Re = 6400.E3 ;* Earth's Radius (m)
  L = Re*2.*pi

  kunit = 0.5*L*(2.*pi) ;* unit of wavenumber

  ;beta = 2.*Omega/(Re/kunit)
  beta = 2.*Omega/pi/2.

  g = 846720.^2. ;* 846720^2 meter per day^2 = 9.8 ms-2

  k_ = FLOAT(k)

  sqrtgh = SQRT(g*h)/kunit

  IF n NE 0 THEN BEGIN

    ;* Iteration for propagating Rossby-gravity Waves *;
    nu_plus = COMPLEX(SQRT(beta*sqrtgh)*SQRT(2.*n+1.+sqrtgh/beta*k_^2.),0)
    FOR j=1,20 DO BEGIN
      nu_plus_old = nu_plus
      nu_plus = SQRT(beta*sqrtgh)*$
        SQRT(2.*n+1.+sqrtgh/beta*k_^2.+k_*sqrtgh/nu_plus_old)
    ENDFOR
    nu_plus = REAL_PART(nu_plus)

    nu_minus = -COMPLEX(SQRT(beta*sqrtgh)*SQRT(2.*n+1.+sqrtgh/beta*k_^2.),0)
    FOR j=1,20 DO BEGIN
      nu_minus_old = nu_minus
      nu_minus = -SQRT(beta*sqrtgh)*$
         SQRT(2.*n+1.+sqrtgh/beta*k_^2.+k_*sqrtgh/nu_minus_old)
    ENDFOR
    nu_minus = REAL_PART(nu_minus)

    ;* Iteration for Equatorial Rossby Wave *;
    nu_0 = -sqrtgh*k_/(sqrtgh/beta*k_^2.+2.*FLOAT(n)+1.)
    FOR j=1,100 DO BEGIN
      nu_0_old = nu_0
      nu_0 = -sqrtgh*k_/(sqrtgh/beta*k_^2.+2.*FLOAT(n)+1.+nu_0_old^2./beta/sqrtgh)
    ENDFOR

  ENDIF ELSE BEGIN

    izero = WHERE(k_ EQ 0.,czero,COMPLEMENT=igood,NCOMPLEMENT=ngood)
    nu_plus = k_*sqrtgh*(0.5+0.5*SQRT(1.+4.*beta/k_^2/sqrtgh))
    nu_minus = k_*sqrtgh*(0.5-0.5*SQRT(1.+4.*beta/k_^2/sqrtgh))
    nu_0 = sqrtgh*k_
    IF czero GT 0 THEN BEGIN
      nu_plus[izero]=SQRT(sqrtgh*beta)*(KEYWORD_SET(nzero_negative) ? -1. : 1.)
      nu_minus[izero]=SQRT(sqrtgh*beta)*(KEYWORD_SET(nzero_negative) ? -1. : 1.)
    ENDIF

  ENDELSE

RETURN, {zero: nu_0, plus: nu_plus, minus: nu_minus}
END