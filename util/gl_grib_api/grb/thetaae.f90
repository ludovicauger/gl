SUBROUTINE THETAAE(t,td,p,tae)

  USE glkind,           ONLY : jprb
  USE konstants,        ONLY : gravit, rair, cp, epsilo

  IMPLICIT none

  REAL(kind=jprb), INTENT(in) :: t, td, p

  REAL(kind=jprb), INTENT(out) :: tae

  REAL (kind=jprb) :: a,b
  REAL (kind=jprb) :: l,pp,q,dtddz,zk,tk,tt,expo

  DATA a,b/9.4_jprb,2350._jprb/

  !     BERÄKNING AV ÅNGBILDNINGSVÄRME:

  pp = 0.01*p

  l = 3.18_jprb*1000._jprb*(1000_jprb-0.8_jprb*T)

  !     BERÄKNING AV BLANDNINGSFÖRHÅLLANDE (TRYCK I HPA):

  q = (epsilo*10._jprb**(a-b/td))/pp

  !     BERÄKNING AV KONDENSATIONSTEMPERATUR:

  dtddz = -gravit*td*td/(t*epsilo*l)

  zk = (t-td)/(gravit/cp+dtddz)

  tk = t-zk*gravit/cp
 
  !     BERÄKNING AV TORR POTENTIELL TEMPERATUR:

  tt = t*((1000._jprb/pp)**(rair/cp))

  !     BERÄKNING AV TÄTA-A-E:

  expo = l*q/(cp*tk)

  tae = tt*2.72_jprb**expo

  RETURN

END SUBROUTINE THETAAE
