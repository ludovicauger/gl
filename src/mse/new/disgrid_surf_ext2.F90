SUBROUTINE DISGRID_SURF_EXT2(KTAG,PFIELD,KGPTOT,PREAL)

!**** *DISGRID_SURF_EXT*  - distribute GRID-POINT DATA 
! the current processor extract ist bloc from the complete field       

!     Purpose.
!     --------
!           AROME/externalised surface file

!**   Interface.
!     ----------
!        *CALL* *DISGRID_SURF_EXT(.....)*

!        Explicit arguments :
!        --------------------
!           - KGPTOT (INPUT) : dimension of PREAL
!           - PREAL  (INPUT) : complete grid point field
!           - PFIELD (OUTPUT) : current proc bloc

!        Implicit arguments :
!        --------------------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        adapted from DISGRID_C,  MPP Group *METEO-FRANCE*
!        S. Malardel (AROME)

!     Modifications.
!     --------------
!        04-03-18 : Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Marguinaud  20-Jul-2010 Change interface and distribute fields
!        P.Marguinaud  11-Sep-2012 Handle NPROC==1 case
!     ------------------------------------------------------------------

USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE MODD_IO_SURF_ARO    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,&
                    & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT ,NGPSET2PE,NLOENG   ,&
                    & NGPTOT   ,NGPTOTMX, N_REGIONS ,N_REGIONS_NS, NPROC

USE MPL_SEND_MOD, ONLY : MPL_SEND
USE MPL_RECV_MOD, ONLY : MPL_RECV

IMPLICIT NONE

INTEGER,INTENT(IN)    :: KTAG
REAL   ,INTENT(OUT)   :: PFIELD(NGPTOT) 
INTEGER,INTENT(IN), OPTIONAL :: KGPTOT 
REAL   ,INTENT(IN), OPTIONAL :: PREAL(:) 

!     ------------------------------------------------------------------

REAL    :: ZFLD(NGPTOTMX)
INTEGER :: IGL1, IGL2, IGLOFF
INTEGER :: ILAST, ILEN, ILOFF
INTEGER :: IOFF, IPROC, ISND
INTEGER :: J, JA, JB, JGL, JI, JLON  

REAL :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('DISGRID_SURF_EXT',0,ZHOOK_HANDLE)

IF (NPROC == 1) THEN
  PFIELD = PREAL
  IF (LHOOK) CALL DR_HOOK('DISGRID_SURF_EXT',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!WRITE(0,*)'sous disgrid_surfext'
!WRITE(0,*)'MYPROC=',MYPROC
!WRITE(0,*)'NSTA =',NSTA
!WRITE(0,*)'NONL =',NONL
!WRITE(0,*)'NPTRFRSTLAT =',NPTRFRSTLAT
!WRITE(0,*)'NFRSTLAT =',NFRSTLAT
!WRITE(0,*)'NLSTLAT =',NLSTLAT
!WRITE(0,*)'NPRCIDS =',NPRCIDS
!WRITE(0,*)'NGPSET2PE =',NGPSET2PE
!WRITE(0,*)'NLOENG =',NLOENG
!WRITE(0,*)'NGPTOT =',NGPTOT
!WRITE(0,*)'NGPTOTMX =',NGPTOTMX
!WRITE(0,*)'N_REGIONS =',N_REGIONS
!WRITE(0,*)'N_REGIONS_NS =',N_REGIONS_NS


DO JA = 1, N_REGIONS_NS

  DO JB = 1, N_REGIONS(JA)

    ISND  = NGPSET2PE(JA,JB)
    IPROC = NPRCIDS(ISND)

    IF (MYPROC == 1) THEN

!       Compute the indices of the bloc associated with current processor

      IGLOFF = NPTRFRSTLAT(JA)
      IGL1   = NFRSTLAT(JA)
      IGL2   = NLSTLAT(JA)

      IOFF = 0

      IF (JA > 1) THEN

        IF ( NLSTLAT(JA-1) == NFRSTLAT(JA) ) THEN
          ILAST = NLSTLAT(JA-1)-1
        ELSE
          ILAST = NLSTLAT(JA-1)
        ENDIF

        DO J = NFRSTLAT(1), ILAST
          IOFF = IOFF + NLOENG(J)
        ENDDO

      ENDIF
         
      ILEN  = 0
      ILOFF = 0

      DO JGL = IGL1, IGL2

        DO JLON=1, NONL(IGLOFF+JGL-IGL1,JB)
          ZFLD(ILEN+JLON) = PREAL(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)
        ENDDO

        ILEN  = ILEN + NONL(IGLOFF+JGL-IGL1,JB)
        ILOFF = ILOFF + NLOENG(JGL)

      ENDDO

      IF (MYPROC /= IPROC) THEN

        CALL MPL_SEND(ZFLD,KDEST=IPROC,KTAG=KTAG,CDSTRING='DISGRID_SURF_EXT:')

      ENDIF

    ELSEIF (MYPROC == IPROC) THEN

      CALL MPL_RECV(ZFLD,KSOURCE=1,KTAG=KTAG,CDSTRING='DISGRID_SURF_EXT:')

    ENDIF
    
    
!     Store data for current processor

    IF (MYPROC == IPROC) THEN
      DO JI = 1, NGPTOT
        PFIELD(JI) = ZFLD(JI)
      ENDDO
    ENDIF


  ENDDO

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DISGRID_SURF_EXT',1,ZHOOK_HANDLE)
END SUBROUTINE DISGRID_SURF_EXT2
