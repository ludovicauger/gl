SUBROUTINE SUFPEZO(LDLAMBUF,PFPGM,PFPNORX,PFPNORY)

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC    ,LALLOPR
USE YOMFPD   , ONLY : NLON     ,NLAT     ,NFPLUN   ,NFPLUX   ,&
            &NFPGUN   ,NFPGUX
USE YOMFPG   , ONLY : NFPRGPG
USE YOMFPEZO , ONLY : EFPGM    ,EFPNORX  ,EFPNORY  ,NFPSTAE  ,&
            &NFPEL    ,NFPEG    ,NSTREFP  ,NFPROMEL ,NFPEX    ,&
            &NFPEBLKS
USE YOMMP    , ONLY : MYPROC
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
#ifdef DOC

!**** *SUFPEZO*  - Setup of variables related to postprocessing on EZONE ;
!                - Biperiodicization of map-factor and compass (Full-POS)

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPEZO*

!        EXPLICIT ARGUMENTS
!        ------------------
!        LDLAMBUF: model buffer shape is used
!        PFPGM  :  map-factor on  C+I domain      (DM global)
!        PFPNORX,
!        PFPNORY: compass on C+I domain


!        IMPLICIT ARGUMENTS
!        --------------------
! See above USE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!     Calls FPBIPER

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        G. Radnoti

!     MODIFICATIONS.
!     --------------
!        980909 ORIGINAL
!        R. El Khatib 99-02-18 Remove LMLEZO
!        R. El Khatib 00-10-24 LDLAMBUF=>biperiodicisation of map factor
!     ------------------------------------------------------------------
#endif



IMPLICIT NONE


!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPFLD

PARAMETER(JPFLD=3)

LOGICAL, INTENT(IN) :: LDLAMBUF
REAL_B, INTENT(INOUT) :: PFPGM(NFPRGPG)
REAL_B, INTENT(INOUT) :: PFPNORX(NFPRGPG),PFPNORY(NFPRGPG)

REAL_B :: ZGPBI(NFPRGPG+NFPEG,JPFLD)

!     IFPEL  : dimension of local extension zone for each processor
!     IPROCG : working array to prepare the distribution of the extension zone
INTEGER_M :: IFPEL(NPROC)
INTEGER_M, ALLOCATABLE :: IPROCG(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIM, IFIELDS, IFPROMEL, IND, IND1, IND2,&
             &ISTART, JE, JLAT, JLON, JROC


#include "namfpezo.h"

!-----------------------------------------------------------------------

IF (LDLAMBUF) THEN

    IND1=NFPGUX*NFPLUX
    ZGPBI(1:IND1,1)=PFPGM  (1:IND1)
    ZGPBI(1:IND1,2)=PFPNORX(1:IND1)
    ZGPBI(1:IND1,3)=PFPNORY(1:IND1)

    IFIELDS=JPFLD
    IDIM=NFPRGPG
    CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,NFPGUX,NLON(1),NLAT(1),&
     &IFIELDS,IDIM,ZGPBI,.TRUE.,.TRUE.)

    PFPGM  (1:NFPRGPG)=ZGPBI(1:NFPRGPG,1)
    PFPNORX(1:NFPRGPG)=ZGPBI(1:NFPRGPG,2)
    PFPNORY(1:NFPRGPG)=ZGPBI(1:NFPRGPG,3)

ELSE

!     1. READ NAMELIST
!        -------------


!*    Set defaults

  NSTREFP=1
  NFPROMEL=NFPEG

!*    Read namelist

  CALL POSNAM(NULNAM,'NAMFPEZO')
  READ(NULNAM,NAMFPEZO)

!*    Controls

  NSTREFP=MAX(1,MIN(NSTREFP,NPROC))


!     2. DISTRIBUTION
!        ------------

  ALLOCATE(IPROCG(NFPEG))
  IPROCG(:) = -999
  DO JE=1,NFPEG
    IPROCG(JE)=MOD(JE-1,NSTREFP)+1
  ENDDO
  DO JROC=1,NPROC
    IFPEL(JROC)=COUNT(IPROCG == JROC)
  ENDDO
  DEALLOCATE(IPROCG)

  ALLOCATE(NFPSTAE(NSTREFP))
  IF (LALLOPR) THEN
    WRITE(NULOUT,9990) 'NFPSTAE',SIZE(NFPSTAE),SHAPE(NFPSTAE)
  ENDIF
  NFPSTAE(1)=1
  DO JROC=2,NSTREFP
    NFPSTAE(JROC)=NFPSTAE(JROC-1)+IFPEL(JROC-1)
  ENDDO

  NFPEL=IFPEL(MYPROC)
  NFPEX=MAXVAL(IFPEL)

  IFPROMEL=MIN(NFPROMEL,NFPEL)
  NFPROMEL=MAX(1,IFPROMEL+1-MOD(IFPROMEL,2))

  NFPEBLKS=(NFPEL-1)/NFPROMEL + 1


!     3. PRINTS OUT
!        ----------

  WRITE(NULOUT,'('' YOMFPEZO : '')')
  WRITE(UNIT=NULOUT,FMT='('' NFPROMEL = '',I7,&
   &'' NSTREFP = '',I5,'' NFPEL = '',I5,&
   &'' NFPEX = '',I5,'' NFPEBLKS = '',I5)') NFPROMEL,NSTREFP,&
   &NFPEL,NFPEX,NFPEBLKS
  WRITE(UNIT=NULOUT,FMT=*) '(JROC IFPEL NFPSTAE)'
  WRITE(UNIT=NULOUT,FMT='(I4,2I7)')&
   &(JROC,IFPEL(JROC),NFPSTAE(JROC),JROC=1,NSTREFP)


!     4. BIPERIODICISATION OF EXTENSION ZONE & DISTRIBUTION
!        --------------------------------------------------

  ALLOCATE(EFPGM(NFPEL))
  ALLOCATE(EFPNORX(NFPEL))
  ALLOCATE(EFPNORY(NFPEL))
  IF (LALLOPR) THEN
    WRITE(NULOUT,9990) 'EFPGM  ',SIZE(EFPGM  ),SHAPE(EFPGM  )
    WRITE(NULOUT,9990) 'EFPNORX',SIZE(EFPNORX),SHAPE(EFPNORX)
    WRITE(NULOUT,9990) 'EFPNORY',SIZE(EFPNORY),SHAPE(EFPNORY)
  ENDIF

  IF (NFPEL > 0) THEN

    ZGPBI(1:NFPRGPG,1)=PFPGM  (1:NFPRGPG)
    ZGPBI(1:NFPRGPG,2)=PFPNORX(1:NFPRGPG)
    ZGPBI(1:NFPRGPG,3)=PFPNORY(1:NFPRGPG)

    IFIELDS=JPFLD
    IDIM=NFPRGPG+NFPEG
    CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,NFPGUX,NLON(1),NLAT(1),&
     &IFIELDS,IDIM,ZGPBI,.TRUE.,.TRUE.)

    IND1=1
    IND2=1
    DO JLAT=1,NLAT(1)
      ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
      DO JLON=ISTART,NLON(1)
        IND=(JLAT-1)*NLON(1)+JLON
        IF (IND1 >= NFPSTAE(MYPROC).AND.IND2 <= NFPEL) THEN
          EFPGM  (IND2)=ZGPBI(IND,1)
          EFPNORX(IND2)=ZGPBI(IND,2)
          EFPNORY(IND2)=ZGPBI(IND,3)
          IND2=IND2+1
        ENDIF
        IND1=IND1+1
      ENDDO
    ENDDO

  ENDIF

ENDIF

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUFPEZO
