      function isrcheq(n,array,inc,target)
!     cray function isrcheq
!     description see manual SR-2081
!
      USE PARKIND1, ONLY : JPIM
      IMPLICIT NONE
      INTEGER(KIND=JPIM) :: isrcheq
      INTEGER(KIND=JPIM) :: ARRAY(1+inc*(n-1))
      INTEGER(KIND=JPIM) :: TARGET
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: INC
      INTEGER :: I, J
!
      j=1
      isrcheq=0
      if(n.le.0) return
      if(inc.lt.0) j=1-(n-1)*inc
      do 100 i=1,n
           if(array(j).eq.target) goto 200
           j=j+inc
 100  continue
 200  isrcheq=i
      return
      endfunction isrcheq
