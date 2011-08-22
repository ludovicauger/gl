SUBROUTINE ACADDIM

!**** *ACADDIM * 

!     Purpose.
!     --------
!           Initialization of necessary dimensions in acadfa
!**   Interface.
!     ----------
!        *CALL* *ACADDIM*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :   Common YOMDIMuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :   Common YOMDIMuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :   Common YOMDIMuse glkind, only: jpim,jprbuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :   Common YOMDIMuse glkind, only: jpim,jprbuse glkind, only: jpim,jprb
!        Implicit arguments :   Common YOMDIMuse glkind, only: jpim,jprb
!        Implicit arguments :   Common YOMDIM
!        --------------------   


!     Author.
!     -------
!        Radmila Brozkova  *LACE*

!     Modifications.
!     --------------
!        Original : 00-03-10
!     ------------------------------------------------------------------

!     #include "tsmbkind.h"

USE glkind 

USE YOMCT0   , ONLY : NPRINTLEV, LALLOPR
USE YOMCT0B  , ONLY : LECMWF
USE YOMDIM   , ONLY : NDGLL    ,NDGSUR   ,NDLON, NDGLG,&
                     &NDGSAL, NDGSAG,&
                     &NDGENG , NDGENL, NMSMAX, NSMAX, NDSUR1, NTMAX,&
                     &NCMAX, NTCMAX, NSMIN, NXMAX
USE YEMDIM   , ONLY : NSECPLG, NISNAX
USE YOMGEM   , ONLY : NLOEN,NLOENG,NMEN,NMENG,NSTAGP
USE YOMLUN   , ONLY : NULNAM,NULOUT
USE YEMLAP   , ONLY : NCPL2M   ,NCPL4M   ,&
            &NCPLM    ,NCPL2N   ,NCPL4N   ,NCPLN    ,RLEPDIN  ,&
            &RLEPINN  ,RLEPDIM  ,RLEPINM  ,NESM0    ,NESRN    ,&
            &NESM0G   ,NPME     ,NPNE     ,MVALUE   ,NESPZERO


IMPLICIT NONE
!local variables
INTEGER(KIND=JPIM) :: IROF, JGL

NDGLG=NDGLL
NDGSAL=NDGSAG
NDGENL=NDGENG
NTMAX=NSMAX
NCMAX=NSMAX
NTCMAX=MIN(6,NSMAX)
NSMIN=21
NXMAX=1
ALLOCATE(NSTAGP(NDGSAG:NDGENG))

! aladin grid point
NLOEN(:)=NDLON
NLOENG(:)=NDLON
NMENG(:)=NMSMAX
NMEN(:)=NMENG(:)
IROF=1
  DO JGL=NDGSAG,NDGENG
    NSTAGP(JGL)=IROF
    IROF=IROF+NDLON+NDSUR1
  ENDDO

  WRITE(UNIT=NULOUT,FMT='(''(JGL,NLOEN,NMEN) '')')
  WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
   &(JGL,NLOEN(JGL),NMEN(JGL),JGL=NDGSAG,NDGENG)
! some other switches
NPRINTLEV=2
LALLOPR=.TRUE.
LECMWF=.FALSE.

! Some things missing when using 29t2
!    NISNAX : zonal limit wavenumbers within the ellipse
ALLOCATE(NISNAX(0:NMSMAX))
WRITE(NULOUT,9990) 'NISNAX    ',SIZE(NISNAX    ),SHAPE(NISNAX    )


! This is handled in suefft
! aladin fft
!ALLOCATE(TRIGSE(NDGLG))
!WRITE(NULOUT,9990) 'TRIGSE    ',SIZE(TRIGSE    ),SHAPE(TRIGSE    )
!ALLOCATE(NFAXE(19))
!WRITE(NULOUT,9990) 'NFAXE     ',SIZE(NFAXE     ),SHAPE(NFAXE     )
!ALLOCATE(TRIGSG(NDLON,NDGSAG:NDGENG))
!WRITE(NULOUT,9990) 'TRIGSG   ',SIZE(TRIGSG   ),SHAPE(TRIGSG   )
!ALLOCATE(NFAXG(19,NDGSAG:NDGENG))
!WRITE(NULOUT,9990) 'NFAXG    ',SIZE(NFAXG    ),SHAPE(NFAXG    )

! aladin laplace space
ALLOCATE(NCPL2M  (0:NMSMAX))
WRITE(NULOUT,9990) 'NCPL2M   ',SIZE(NCPL2M   ),SHAPE(NCPL2M   )
ALLOCATE(NCPL4M  (0:NMSMAX))
WRITE(NULOUT,9990) 'NCPL4M   ',SIZE(NCPL4M   ),SHAPE(NCPL4M   )
ALLOCATE(NCPLM  (0:NMSMAX))
WRITE(NULOUT,9990) 'NCPLM   ',SIZE(NCPLM   ),SHAPE(NCPLM   )
ALLOCATE(NCPL2N  (0:NSMAX))
WRITE(NULOUT,9990) 'NCPL2N   ',SIZE(NCPL2N   ),SHAPE(NCPL2N   )
ALLOCATE(NCPL4N  (0:NSMAX))
WRITE(NULOUT,9990) 'NCPL4N   ',SIZE(NCPL4N   ),SHAPE(NCPL4N   )
ALLOCATE(NCPLN  (0:NSMAX))
WRITE(NULOUT,9990) 'NCPLN   ',SIZE(NCPLN   ),SHAPE(NCPLN   )
ALLOCATE(RLEPDIN(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPDIN ',SIZE(RLEPDIN ),SHAPE(RLEPDIN )
ALLOCATE(RLEPINN(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPINN ',SIZE(RLEPINN ),SHAPE(RLEPINN )
ALLOCATE(RLEPDIM(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPDIM ',SIZE(RLEPDIM ),SHAPE(RLEPDIM )
ALLOCATE(RLEPINM(1:NSECPLG))
WRITE(NULOUT,9990) 'RLEPINM ',SIZE(RLEPINM ),SHAPE(RLEPINM )
ALLOCATE(NESM0  (0:NMSMAX ))
WRITE(NULOUT,9990) 'NESM0   ',SIZE(NESM0   ),SHAPE(NESM0   )
ALLOCATE(NESM0G (0:NMSMAX ))
WRITE(NULOUT,9990) 'NESM0G  ',SIZE(NESM0G  ),SHAPE(NESM0G  )
ALLOCATE(NESRN  (0:NSMAX ))
WRITE(NULOUT,9990) 'NESRN   ',SIZE(NESRN   ),SHAPE(NESRN   )
ALLOCATE(NPME   (0:NMSMAX ))
WRITE(NULOUT,9990) 'NPME    ',SIZE(NPME    ),SHAPE(NPME    )
ALLOCATE(NPNE   (0:NSMAX ))
WRITE(NULOUT,9990) 'NPNE    ',SIZE(NPNE    ),SHAPE(NPNE    )

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
RETURN
END SUBROUTINE ACADDIM
