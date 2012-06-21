#ifdef VPP
#endif
SUBROUTINE WRIMOVA(KVERS, CLMOD, KUSED,KNINDAT,KNSSSSS,KNSTTYP,&
           &PRSTRET,PRLOCEN,PRMUCEN,KNDLON,KNDGLG,KNSMAX,KNFLEVG,&
           &PRLATIG,KNLOENG,KNDGSAG,KNDGENG,KNpppSh)

!**** *WRIMOVA* -

!     Purpose.
!     --------
!        Write Header of movies file in 32 bits

!**   Interface.
!     ----------
!        *CALL* *WRIMOVA*


!     Method.
!     -------

!     Author.
!     -------

!     Modifications.
!     --------------
!        Original : 98-03-13
!     ------------------------------------------------------------------



#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNDGENG
INTEGER_M :: KNDGSAG
INTEGER_M :: KNpppSh

INTEGER_M :: KUSED,KVERS,KNINDAT,KNSSSSS,KNSTTYP,KNDLON
INTEGER_M :: KNDGLG,KNSMAX,KNFLEVG,KNLOENG(KNDGSAG:KNDGENG)
INTEGER_M :: KNDLUXG,KNDLUNG,KNDGUXG,KNDGUNG
REAL_M :: ZRSTRET,ZRLOCEN,ZRMUCEN,ZRLATIG(KNDGSAG:KNDGENG)
REAL_B :: PRSTRET,PRLOCEN,PRMUCEN,PRLATIG(KNDGSAG:KNDGENG)
CHARACTER CLMOD*4

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLat


ZRSTRET=PRSTRET
ZRLOCEN=PRLOCEN
ZRMUCEN=PRMUCEN
Write (KNpppSh) KVERS, CLMOD, KUSED
Write (KNpppSh) KNINDAT,KNSSSSS,&
                &KNSTTYP,ZRSTRET,ZRLOCEN,ZRMUCEN,&
                &KNDLON,KNDGLG,KNSMAX,KNFLEVG
!     * Latitudes of gaussian grid
ZRLATIG(1:KNdglg)=PRLATIG(1:KNdglg)
Write (KNpppSh) (ZRLATIG(JLat),JLat=1,KNdglg)
!     * Number of points par latitude
Write (KNpppSh) (KNLOENG(JLat),JLat=1,KNdglg)

RETURN
END SUBROUTINE WRIMOVA


