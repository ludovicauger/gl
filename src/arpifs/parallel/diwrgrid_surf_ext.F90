SUBROUTINE DIWRGRID_SURF_EXT(KIOPROC,KNUM,KIND,KDIM,PREAL)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : MYPROC   ,NSTA     ,NONL     ,&
 & NPTRFRSTLAT,NFRSTLAT ,NLSTLAT  ,NPRCIDS ,NGPSET2PE, &
 & M_BARRINC_DIWRGRID
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMGEM   , ONLY : NLOENG, NGPTOT, NGPTOTG, NGPTOTMX, NGPTOTL
USE YOMCT0   , ONLY : N_REGIONS ,N_REGIONS_NS ,NPRINTLEV,NPROC
USE YOMDIM   , ONLY : NDGLG,NDGUXG,NDLON
USE YOMTRANS , ONLY : RDISTR_E
USE MPL_MODULE,ONLY : MPL_GATHERV, MPL_BARRIER
USE OML_MOD  , ONLY : OML_IN_PARALLEL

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
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 98-03-13 VALPARAISO team
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - PREAL does not contain polar values any longer, and non polar
!            values are stored from its element 1 in all cases.
!          - removal of dummy argument LDWRMO.
!        Modified: 00-09-01 by D.Dent : MPE to MPL conversion
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Y.Seity       17-Nov-2008 bf for procs dealing with E-zone only
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIOPROC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIND 
REAL(KIND=JPRB),INTENT(INOUT)    :: PREAL(KDIM)

!     ------------------------------------------------------------------

!REAL(KIND=JPRB) :: ZFLD(NGPTOTMX)
REAL(KIND=JPRB),ALLOCATABLE    :: ZFLD(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: IRECVCOUNTS(:)

INTEGER(KIND=JPIM),SAVE :: ICALLCNT = 0
INTEGER(KIND=JPIM) :: IBARRINC

INTEGER(KIND=JPIM) ::  IGL1, IGL2, IGLOFF, ILAST, ILEN, ILENB, ILOFF, IOFF, IRCV, &
     & J, JA, JB, JGL, JLON, IPROCNS, IE, IPTE, IGPTOT
CHARACTER(LEN=22), PARAMETER :: CLDIWRGRID_SURF_EXT(0:1) = &
     & (/'DIWRGRID_SURF_EXT>SEND','DIWRGRID_SURF_EXT<RECV'/)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK(CLDIWRGRID_SURF_EXT(KIND),0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IBARRINC = M_BARRINC_DIWRGRID
ILEN=NGPTOT

IF (KIND == 0) THEN

!     send fields to output node  :  KIOPROC

   CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
        & CDSTRING='DIWRGRID_SURF_EXT>SEND:')

ELSE IF (KIND == 1) THEN

!     KIOPROC receives gridpoint field

  ALLOCATE(IRECVCOUNTS(1:SUM(N_REGIONS(1:N_REGIONS_NS))))
  IRECVCOUNTS(:) = 0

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

  ILENB = 0
  DO JA=1,IPROCNS
     DO JB=1,N_REGIONS(JA)
        IRCV=NGPSET2PE(JA,JB)
        IGPTOT = NGPTOTL(JA,JB)
        ILENB = ILENB + IGPTOT
        IRECVCOUNTS(IRCV) = IGPTOT
     ENDDO
  ENDDO

  ALLOCATE(ZFLD(1:ILENB))

  CALL MPL_GATHERV(PREAL(1:ILEN),NPRCIDS(KIOPROC),&
       & PRECVBUF=ZFLD, KRECVCOUNTS=IRECVCOUNTS, &
       & CDSTRING='DIWRGRID_SURF_EXT<RECV:')

  DO JA=1,IPROCNS
    DO JB=1,N_REGIONS(JA)
      IRCV=NGPSET2PE(JA,JB)
      IGPTOT=IRECVCOUNTS(IRCV)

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
      ILEN=SUM(IRECVCOUNTS(1:IRCV))-IGPTOT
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

ENDIF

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

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK(CLDIWRGRID_SURF_EXT(KIND),1,ZHOOK_HANDLE)
END SUBROUTINE DIWRGRID_SURF_EXT
