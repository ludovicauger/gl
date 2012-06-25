subroutine bsslzr(pbes,knum)

!**** *BSSLZR* - ROUTINE TO RETURN ZEROS OF THE J0 *BESSEL FUNCTION.

!     PURPOSE.
!     --------

!          *BSSLZR* RETURNS *KNUM* ZEROS, OR IF *KNUM>50,* *KNUM*
!     APPROXIMATE ZEROS OF THE *BESSEL FUNCTION J0.

!**   INTERFACE.
!     ----------

!          *CALL* *BSSLZR(PBES,KNUM)*

!               *PBES*   - ARRAY, DIMENSIONED *KNUM,* TO RECEIVE THE
!                          VALUES.
!               *KNUM*   - NUMBER OF ZEROS REQUESTED.

!     METHOD.
!     -------

!          THE FIRST 50 VALUES ARE OBTAINED FROM A LOOK UP TABLE. ANY
!     ADDITIONAL VALUES REQUESTED ARE INTERPOLATED.

implicit none

integer knum
double precision pbes(knum)

double precision zpi
integer j,inum
double precision zbes(50)
data zbes        / 2.4048255577,   5.5200781103, &
  &    8.6537279129,  11.7915344391,  14.9309177086,  18.0710639679, &
  &   21.2116366299,  24.3524715308,  27.4934791320,  30.6346064684, &
  &   33.7758202136,  36.9170983537,  40.0584257646,  43.1997917132, &
  &   46.3411883717,  49.4826098974,  52.6240518411,  55.7655107550, &
  &   58.9069839261,  62.0484691902,  65.1899648002,  68.3314693299, &
  &   71.4729816036,  74.6145006437,  77.7560256304,  80.8975558711, &
  &   84.0390907769,  87.1806298436,  90.3221726372,  93.4637187819, &
  &   96.6052679510,  99.7468198587, 102.8883742542, 106.0299309165, &
  &  109.1714896498, 112.3130502805, 115.4546126537, 118.5961766309, &
  &  121.7377420880, 124.8793089132, 128.0208770059, 131.1624462752, &
  &  134.3040166383, 137.4455880203, 140.5871603528, 143.7287335737, &
  &  146.8703076258, 150.0118824570, 153.1534580192, 156.2950342685/

!     ------------------------------------------------------------------

!*         1.     EXTRACT VALUES FROM LOOK UP TABLE.


inum=min0(knum,50)

do j=1,inum
  pbes(j)=zbes(j)
enddo

!     ------------------------------------------------------------------

!*         2.     INTERPOLATE REMAINING VALUES.
!                 ----------- --------- -------

zpi=2.*asin(1.0)
do j=51,knum
  pbes(j)=pbes(j-1)+zpi
enddo

!     ------------------------------------------------------------------

end
