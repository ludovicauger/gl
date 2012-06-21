      SUBROUTINE SUFPEZO(KD1,KFPRGP,PFPGM,PFPNORX,PFPNORY)

      USE YOMCT0   , ONLY  :LMESSP   ,LMLTSK   ,NPROC    ,LALLOPR
      USE YOMFPD   , ONLY  : NLON    ,NLAT     ,NFPLUN   ,NFPLUX   ,
     &            NFPGUN   ,NFPGUX
      USE YOMFPEZO , ONLY : EFPGM    ,EFPNORX  ,EFPNORY  ,NFPSTAE  ,
     &            NFPEL    ,NFPEG    ,NSTREFP  ,NFPROMEL ,NFPEX    ,
     &            LMLEZO   ,NFPEBLKS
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
!        KD1    : number of output points on C+I+E full domain
!        KFPRGP : number of output points on C+I domain 
!        PFPGM  :  map-factor on  C+I domain      (DM global) 
!        PFPNORX,
!        PFPNORY: compass on C+I domain
!        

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
!     ------------------------------------------------------------------
#endif


      IMPLICIT LOGICAL(L)
      PARAMETER(JPFLD=3)
      INTEGER, INTENT(IN) :: KFPRGP, KD1
      REAL,    INTENT(IN) :: PFPGM(KFPRGP)
      REAL,    INTENT(IN) :: PFPNORX(KFPRGP),PFPNORY(KFPRGP)

      REAL ZGPBI(KD1,JPFLD)

!     IFPEL  : dimension of local extension zone for each processor
!     IPROCG : working array to prepare the distribution of the extension zone
      INTEGER IFPEL(NPROC)
      INTEGER, ALLOCATABLE :: IPROCG(:)       
!

#include "namfpezo.h"

!-----------------------------------------------------------------------
!
!     1. READ NAMELIST
!        -------------

      NFPEG=KD1-KFPRGP

!*    Set defaults

      NSTREFP=1
      NFPROMEL=NFPEG
      LMLEZO=.FALSE.

!*    Read namelist

      CALL POSNAM(NULNAM,'NAMFPEZO')
      READ(NULNAM,NAMFPEZO)

!*    Controls

      LMLEZO=LMLEZO.AND.LMLTSK
      NSTREFP=MAX(1,MIN(NSTREFP,NPROC))


!     2. DISTRIBUTION
!        ------------

      ALLOCATE(IPROCG(NFPEG))
      IPROCG(:) = -999
      DO JE=1,NFPEG
        IPROCG(JE)=MOD(JE-1,NSTREFP)+1
      ENDDO      
      DO JROC=1,NPROC
        IFPEL(JROC)=COUNT(IPROCG.EQ.JROC)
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
      WRITE(UNIT=NULOUT,FMT='('' LMLEZO = '',L2,'' NFPROMEL = '',I7,
     & '' NSTREFP = '',I5,'' NFPEG = '',I5,'' NFPEL = '',I5,
     & '' NFPEX = '',I5,'' NFPEBLKS = '',I5)') LMLEZO,NFPROMEL,NSTREFP,
     & NFPEG,NFPEL,NFPEX,NFPEBLKS
      WRITE(UNIT=NULOUT,*) '(JROC IFPEL NFPSTAE)'
      WRITE(UNIT=NULOUT,FMT='(I4,2I7)') 
     & (JROC,IFPEL(JROC),NFPSTAE(JROC),JROC=1,NSTREFP)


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

      IF (NFPEL.GT.0) THEN

        ZGPBI(1:KFPRGP,1)=PFPGM(1:KFPRGP)
        ZGPBI(1:KFPRGP,2)=PFPNORX(1:KFPRGP)
        ZGPBI(1:KFPRGP,3)=PFPNORY(1:KFPRGP)

        IFIELDS=JPFLD
        CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,NFPGUX,NLON(1),NLAT(1),
     &   IFIELDS,KD1,ZGPBI,.TRUE.,.TRUE.) 

        IND1=1
        IND2=1
        DO JLAT=1,NLAT(1)
          ISTART=1+NFPLUX*MIN(1,NFPGUX/JLAT)
          DO JLON=ISTART,NLON(1)
            IND=(JLAT-1)*NLON(1)+JLON
            IF (IND1.GE.NFPSTAE(MYPROC).AND.IND2.LE.NFPEL) THEN
              EFPGM  (IND2)=ZGPBI(IND,1)
              EFPNORX(IND2)=ZGPBI(IND,2)
              EFPNORY(IND2)=ZGPBI(IND,3)
              IND2=IND2+1              
            ENDIF   
            IND1=IND1+1
          ENDDO
        ENDDO      

      ENDIF

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END
