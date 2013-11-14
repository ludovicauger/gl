      function isrcheq(n,array,inc,target)
!     cray function isrcheq
!     description see manual SR-2081
!
      IMPLICIT NONE
      INTEGER :: isrcheq
      INTEGER :: ARRAY, TARGET, N, INC
      INTEGER :: I, J
!
      dimension array(1+inc*(n-1))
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
      end
