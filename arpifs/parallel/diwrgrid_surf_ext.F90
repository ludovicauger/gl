SUBROUTINE DIWRGRID_SURF_EXT(YDGEOMETRY,KIOPROC,KNUM,KIND,KDIM,PREAL,LD_GATHERV)

!**** *DIWRGRID_SURF_EXT*  - SEND OR RECEIVE GRID-POINT DATA (OUTPUT) FOR
!                            EXTERNALISED SURFACE

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *DIWRGRID_SURF_EXT(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        The grid point fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!      MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y.Seity       17-Nov-2008 bf for procs dealing with E-zone only
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPROC, MYPROC, NPRCIDS, M_BARRINC_DIWRGRID,&
 & NGPSET2PE, N_REGIONS, N_REGIONS_NS, N_REGIONS_EW, NPRINTLEV
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMTRANS , ONLY : RDISTR_E
USE MPL_MODULE,ONLY : MPL_GATHERV, MPL_BARRIER, MPL_SEND, MPL_RECV
USE OML_MOD  , ONLY : OML_IN_PARALLEL

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIOPROC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIND 
REAL(KIND=JPRB),INTENT(INOUT)    :: PREAL(KDIM)
LOGICAL, INTENT(IN), OPTIONAL    :: LD_GATHERV

!     ------------------------------------------------------------------

LOGICAL                          :: LL_GATHERV
REAL(KIND=JPRB),ALLOCATABLE    :: ZFLD(:)
REAL(KIND=JPRB),ALLOCATABLE    :: ZREAL(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IRECVCOUNTS(:)

INTEGER(KIND=JPIM),SAVE :: ICALLCNT = 0
INTEGER(KIND=JPIM) :: IBARRINC

INTEGER(KIND=JPIM) ::  IGL1, IGL2, IGLOFF, ILAST, ILEN, ILENB, ILOFF, IOFF, IRCV,&
     & J, JA, JB, JGL, JLON, IPROCNS, IE, IPTE, IGPTOT, ITAG
CHARACTER(LEN=22), PARAMETER :: CLDIWRGRID_SURF_EXT(0:1) =&
     & (/'DIWRGRID_SURF_EXT>SEND','DIWRGRID_SURF_EXT<RECV'/)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DIWRGRID_SURF_EXT',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGUXG=>YDDIM%NDGUXG, NDLON=>YDDIM%NDLON, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTL=>YDGEM%NGPTOTL, NLOENG=>YDGEM%NLOENG, &
 & NFRSTLAT=>YDMP%NFRSTLAT, NLSTLAT=>YDMP%NLSTLAT, NONL=>YDMP%NONL, &
 & NPTRFRSTLAT=>YDMP%NPTRFRSTLAT, NSTA=>YDMP%NSTA)

!     ------------------------------------------------------------------

LL_GATHERV = .FALSE.
IF (PRESENT(LD_GATHERV)) LL_GATHERV = LD_GATHERV

! Compute number of processors dealing only with E-Zone exclusively (not surfex)

IPROCNS=N_REGIONS_NS
IF ( N_REGIONS_NS == NPROC ) THEN
   IPTE=0
   IE=INT(RDISTR_E*(NDGLG-NDGUXG))*NDLON
   DO JA = NPROC,1,-1
      IPTE=IPTE+NGPTOTL(JA,1)  
      IF (IPTE <= IE) THEN
         IPROCNS=IPROCNS-1
      ENDIF
   ENDDO
ENDIF

IF (LL_GATHERV .AND. NPROC /= IPROCNS*N_REGIONS_EW) THEN
   LL_GATHERV = .FALSE. ! Sorry: Must be reset to FALSE as not all PEs participate -- avoids deadlock
ENDIF

IBARRINC = M_BARRINC_DIWRGRID
ILEN=NGPTOT

IF (KIND == 0) THEN

!     send fields to output node  :  KIOPROC

   IF (LL_GATHERV) THEN
      CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
           & CDSTRING='DIWRGRID_SURF_EXT>SEND:')
   ELSE
      IF (NGPTOT > 0) THEN
         ILEN=NGPTOT
         ITAG=MTAGDISTGP+KNUM
         IF(KIOPROC /= MYPROC)THEN
            CALL MPL_SEND(PREAL(1:ILEN),KDEST=NPRCIDS(KIOPROC),KTAG=ITAG, &
                 & CDSTRING='DIWRGRID_SURF_EXT:')  
            IF (NPRINTLEV == 2) THEN
               WRITE(NULOUT,*) 'DIWRGRID : send gridpoint field',&
                    & ' num ',KNUM,' from ',MYPROC,' to ',KIOPROC,&
                    & ' with tag ',ITAG  
            ENDIF
         ENDIF
      ENDIF
   ENDIF

ELSEIF (KIND == 1) THEN

!     KIOPROC receives gridpoint field

  ALLOCATE(IRECVCOUNTS(1:SUM(N_REGIONS(1:N_REGIONS_NS))))
  IRECVCOUNTS(:) = 0
  ALLOCATE(ZREAL(NGPTOT))
  ZREAL(1:NGPTOT) = PREAL(1:NGPTOT)

  ILENB = 0
  DO JA=1,IPROCNS
     DO JB=1,N_REGIONS(JA)
        IRCV=NGPSET2PE(JA,JB)
        IGPTOT = NGPTOTL(JA,JB)
        IRECVCOUNTS(IRCV) = IGPTOT
        IF (LL_GATHERV) THEN
           ILENB = ILENB + IGPTOT
        ELSE
           ILENB = MAX(ILENB, IGPTOT)
        ENDIF
     ENDDO
  ENDDO

  ALLOCATE(ZFLD(1:ILENB))

  IF (LL_GATHERV) THEN
     CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
          & PRECVBUF=ZFLD, KRECVCOUNTS=IRECVCOUNTS, &
          & CDSTRING='DIWRGRID_SURF_EXT<RECV:')
  ENDIF

  DO JA=1,IPROCNS
    DO JB=1,N_REGIONS(JA)
      IRCV=NGPSET2PE(JA,JB)
      IGPTOT=IRECVCOUNTS(IRCV)
      
      IF (.NOT.LL_GATHERV) THEN
         IF (IRCV /= KIOPROC) THEN
            IF (IGPTOT > 0) THEN
               ITAG=MTAGDISTGP+KNUM
               CALL MPL_RECV(ZFLD(1:ILENB),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
                    & CDSTRING='DIWRGRID_SURF_EXT:')
               IF (NPRINTLEV == 2) THEN
                  WRITE(NULOUT,*) 'DIWRGRID : recv gridpoint field',&
                       & ' num ',KNUM,' from ',IRCV,' to ',KIOPROC,&
                       & ' with tag ',ITAG  
               ENDIF
            ENDIF
         ELSE
            DO J=1,NGPTOT
               ZFLD(J)=ZREAL(J)
            ENDDO
         ENDIF
      ENDIF

      IGLOFF=NPTRFRSTLAT(JA)
      IGL1  = NFRSTLAT(JA)
      IGL2  = NLSTLAT(JA)
      IOFF=0
      IF (JA > 1) THEN
        IF (NLSTLAT(JA-1) == NFRSTLAT(JA)) THEN
          ILAST=NLSTLAT(JA-1)-1
        ELSE
          ILAST=NLSTLAT(JA-1)
        ENDIF
        DO J=NFRSTLAT(1),ILAST
          IOFF=IOFF+NLOENG(J)
        ENDDO
      ENDIF
      IF (LL_GATHERV) THEN
         ILEN=SUM(IRECVCOUNTS(1:IRCV))-IGPTOT
      ELSE
         ILEN=0
      ENDIF
      ILOFF=0
      DO JGL=IGL1,IGL2
        DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
          PREAL(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)=&
           & ZFLD(ILEN+JLON)  
        ENDDO
        ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
        ILOFF=ILOFF + NLOENG(JGL)
      ENDDO
    ENDDO
  ENDDO

  DEALLOCATE(ZFLD)
  DEALLOCATE(IRECVCOUNTS)
  DEALLOCATE(ZREAL)

ENDIF

IF (LL_GATHERV .AND. IBARRINC > 0) THEN
   !-- Stop flooding by preventing the "runaway" senders i.e. non-ROOTs
   !   in MPL_GATHERV() to get too much ahead of the ROOT-receiver
   IF (OML_IN_PARALLEL()) THEN
      CALL MPL_BARRIER(CDSTRING='DIWRGRID_SURF_EXT:')
   ELSE
      ICALLCNT = ICALLCNT + 1
      IF (MOD(ICALLCNT,IBARRINC) == 0) THEN
         CALL MPL_BARRIER(CDSTRING='DIWRGRID_SURF_EXT:')
         ICALLCNT = 0
      ENDIF
   ENDIF
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DIWRGRID_SURF_EXT',1,ZHOOK_HANDLE)
END SUBROUTINE DIWRGRID_SURF_EXT
