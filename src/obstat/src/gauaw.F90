subroutine gauaw(pa,pw,k)

!**** *GAUAW* - COMPUTE ABSCISSAS AND WEIGHTS FOR *GAUSSIAN INTEGRATION.

!     PURPOSE.
!     --------

!          *GAUAW* IS CALLED TO COMPUTE THE ABSCISSAS AND WEIGHTS REQUIR
!     TO PERFORM *GAUSSIAN INTEGRATION.

!**   INTERFACE.
!     ----------

!          *CALL* *GAUAW(PA,PW,K)*

!               *PA*     - ARRAY, LENGTH AT LEAST *K,* TO RECEIVE ABSCIS
!                          ABSCISSAS.
!               *PW*     - ARRAY, LENGTH AT LEAST *K,* TO RECEIVE
!                          WEIGHTS.

!     METHOD.
!     -------

!     -------

!          THE ZEROS OF THE *BESSEL FUNCTIONS ARE USED AS STARTING
!     APPROXIMATIONS FOR THE ABSCISSAS. NEWTON ITERATION IS USED TO
!     IMPROVE THE VALUES TO WITHIN A TOLLERENCE OF *EPS.*

!     EXTERNAL.
!     ---------

!          *BSSLZR* - ROUTINE TO OBTAIN ZEROS OF *BESSEL FUNCTIONS.

implicit none

integer k
double precision pa(k),pw(k)

double precision :: zeps = 1.e-14
double precision zpi, zc, zxz, zkm2, zkm1, zfn, zpk, zkmrk, zsp, zvsp
integer ifk, ikk, js, iter, jn, il

!     ------------------------------------------------------------------

!*         1.     SET CONSTANTS AND FIND ZEROS OF BESSEL FUNCTION.
!                 --- --------- --- ---- ----- -- ------ ---------

zpi=2.*asin(1.0)
zc=(1.-(2.0/zpi)**2)*0.25
ifk=k
ikk=k/2
call bsslzr(pa,ikk)

do js=1,ikk
  zxz=cos(pa(js)/sqrt((ifk+0.5)**2+zc))
!*                 GIVING THE FIRST APPROXIMATION FOR *ZXZ.*
  iter=0

!     ------------------------------------------------------------------

!*         2.     COMPUTE ABSCISSAS AND WEIGHTS.
!                 ------- --------- --- -------

!*         2.1     SET VALUES FOR NEXT ITERATION.

  210    continue
  zkm2=1.
  zkm1=zxz
  iter=iter+1
  if(iter.gt.10) go to 300

!*         2.2     COMPUTATION OF THE *LEGENDRE POLYNOMIAL.

  do jn=2,k
    zfn=jn
    zpk=((2.*zfn-1.)*zxz*zkm1-(zfn-1.)*zkm2)/zfn
    zkm2=zkm1
    zkm1=zpk
  enddo

  zkm1=zkm2
  zkmrk=(ifk*(zkm1-zxz*zpk))/(1.-zxz**2)
  zsp=zpk/zkmrk
  zxz=zxz-zsp
  zvsp=abs(zsp)
  if(zvsp.gt.zeps) go to 210

!*         2.3     ABSCISSAS AND WEIGHTS.

  pa(js)=zxz
  pw(js)=(2.*(1.-zxz**2))/(ifk*zkm1)**2

!*         2.4     ODD *K* COMPUTATION OF WEIGHT AT THE EQUATOR.

  if (k.ne.ikk*2) then
    pa(ikk+1)=0.
    zpk=2./ifk**2

    do jn=2,k,2
      zfn=jn
      zpk=zpk*zfn**2/(zfn-1.)**2
    enddo

    pw(ikk+1)=zpk
  else

!*         2.5     USE SYMMETRY TO OBTAIN REMAINING VALUES.

    do jn=1,ikk
      il=k+1-jn
      pa(il)=-pa(jn)
      pw(il)=pw(jn)
    enddo

  endif
enddo

return

!     ------------------------------------------------------------------

!*         3.     ERROR PROCESSING.
!                 ----- -----------

  300 continue
write(6,9901)
 9901 format(//,'  gauaw failed to converge after 10 iterations.')
stop

!     ------------------------------------------------------------------

end
