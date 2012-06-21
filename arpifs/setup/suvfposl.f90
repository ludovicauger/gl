SUBROUTINE SUVFPOSL(KDYNFPL,KFLDFPL,KBITFPL,KDOMFPL,KINDFPL,PLEVL,&
                    &KGT0FPL,KAUXFPL,KGT03FPL,KAUX3FPL,&
                    &KSPAFPL,KSPDFPL,KFLDAFPL,KFLDDFPL,PLEVAFPL,&
                    &PLEVDFPL,KFLDFPXL,PLEVFPXL,KBITFPXL,&
                    &KFIELDS,KDOM,KFPSPA,KFPSPD,KFPAUXB,&
                    &KDYNFPB,KFLDFPD,KBITFPD,KDOMFPD,KINDFPD,PLEVD,&
                    &KGT0FPB,KAUXFPB,KGT03FP,KAUX3FP,&
                    &KSPAFP,KSPDFP,KFLDAFP,KFLDDFP,PLEVAFP,&
                    &PLEVDFP,KFLDFPX,PLEVFPX,KBITFPX,KCSPAFP,&
                    &KCSPDFP,KCSPAFPL,KCSPDFPL)

#ifdef DOC

!**** *SUVFPOSL*  - INITIALIZE COMMON YOMFP4L WHICH CONTAINS THE WORKING
!                   VARIABLES AND ARRAYS TO WRITE OUT THE DYNAMIC
!                   POST-PROCESSED FIELDS
!     PURPOSE.
!     --------
!        Simple copy.

!**   INTERFACE.
!     ----------
!       *CALL* *SUVFPOSL*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT :
!     KDYNFPB: number of fields in GDFPBUF
!     KFLDFPD: field pointer
!     KBITFPD: number of bit when writing output file
!     KDOMFPD: number of subdomains for each field
!     KINDFPD: indexes of subdomains for each field
!     PLEVD  : level value
!     KGT0FPB: number of fields in GT0BUF during an horizontal pp. time step
!     KGT03FP: number of 3D fields in GT0BUF during an horizontal pp. time step
!     KAUXFPB: number of fields in GAUXBUF (fields to remain unfited)
!     KAUX3FP: number of 3D fields in GAUXBUF (fields to remain unfited)
!     KFIELDS: max. number of fields in GDFPBUF
!     KDOM   : max. number of subdomains
!     KFPSPA : max. number of fields in SPAFP
!     KFPSPD : max. number of fields in SPDFP
!     KFLDAFP : field pointers in SPAFP
!     KFLDDFP : field pointers in SPDFP
!     PLEVAFP : level values in SPAFP
!     PLEVDFP : level values in SPDFP
!     KFLDFPX : field pointers in GAUXBUF
!     PLEVFPX : level values in GAUXBUF
!     KBITFPX : number of bit when writing out GAUXBUF
!     KCSPAFP : number of bit when writing out SPAFP
!     KCSPDFP : number of bit when writing out SPDFP
!         OUTPUT:
!     KDYNFPL: lagged number of fields
!     KFLDFPL: lagged field pointer
!     KBITFPL: lagged number of bit when writing output file
!     KDOMFPL: lagged number of subdomains for each field
!     KINDFPL: lagged indexes of subdomains for each field
!     PLEVD  : lagged level value
!     KGT0FPL: lagged number of fields in GT0BUF during an horizontal pp. time s
!     KGT03FPL: lagged number of 3D fields in GT0BUF during an horizontal pp. ti
!     KAUXFPL: lagged number of fields in GAUXBUF (fields to remain unfited)
!     KAUX3FPL: lagged number of 3D fields in GAUXBUF (fields to remain unfited)
!     KSPAFPL : number of fields in SPAFP
!     KSPDFPL : number of fields in SPDFP
!     KFLDAFPL : lagged field pointers in SPAFP
!     KFLDDFPL : lagged field pointers in SPDFP
!     PLEVAFPL : lagged level values in SPAFP
!     PLEVDFPL : lagged level values in SPDFP
!     KFLDFPXL : lagged field pointers in GAUXBUF
!     PLEVFPXL : lagged level values in GAUXBUF
!     KBITFPXL : lagged number of bit when writing out GAUXBUF
!     KCSPAFPL : lagged number of bit when writing out SPAFP
!     KCSPDFPL : lagged number of bit when writing out SPDFP

!        IMPLICIT ARGUMENTS
!        --------------------
!        None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!    R. El Khatib : 98-04-06  Tunable spectral packing
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAUX3FP
INTEGER_M :: KAUX3FPL
INTEGER_M :: KAUXFPB
INTEGER_M :: KAUXFPL
INTEGER_M :: KDOM
INTEGER_M :: KDYNFPB
INTEGER_M :: KDYNFPL
INTEGER_M :: KFIELDS
INTEGER_M :: KFPAUXB
INTEGER_M :: KFPSPA
INTEGER_M :: KFPSPD
INTEGER_M :: KGT03FP
INTEGER_M :: KGT03FPL
INTEGER_M :: KGT0FPB
INTEGER_M :: KGT0FPL
INTEGER_M :: KSPAFP
INTEGER_M :: KSPAFPL
INTEGER_M :: KSPDFP
INTEGER_M :: KSPDFPL



INTEGER_M :: KFLDFPL(KFIELDS), KBITFPL(KFIELDS), KDOMFPL(KFIELDS)
INTEGER_M :: KINDFPL(KDOM,KFIELDS)
INTEGER_M :: KFLDFPD(KFIELDS), KBITFPD(KFIELDS), KDOMFPD(KFIELDS)
INTEGER_M :: KINDFPD(KDOM,KFIELDS)
REAL_B :: PLEVL(KFIELDS),PLEVD(KFIELDS)

INTEGER_M :: KFLDAFP(KFPSPA), KFLDDFP(KFPSPD), KFLDFPX(KFPAUXB)
INTEGER_M :: KCSPAFP(KFPSPA), KCSPDFP(KFPSPD)
REAL_B ::    PLEVAFP(KFPSPA), PLEVDFP(KFPSPD), PLEVFPX(KFPAUXB)
INTEGER_M :: KFLDAFPL(KFPSPA), KFLDDFPL(KFPSPD), KFLDFPXL(KFPAUXB)
INTEGER_M :: KCSPAFPL(KFPSPA), KCSPDFPL(KFPSPD)
REAL_B ::    PLEVAFPL(KFPSPA), PLEVDFPL(KFPSPD), PLEVFPXL(KFPAUXB)
INTEGER_M :: KBITFPX(KFPAUXB), KBITFPXL(KFPAUXB)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JD, JFLD



!*       1. INITIALIZE REQUESTS FOR EACH LEVEL TYPE (GRID-POINT OUTPUTS)
!           ------------------------------------------------------------

KDYNFPL=KDYNFPB
KGT0FPL=KGT0FPB
KGT03FPL=KGT03FP
KAUXFPL=KAUXFPB
KAUX3FPL=KAUX3FP
DO JFLD=1,KDYNFPL
  KFLDFPL(JFLD)=KFLDFPD(JFLD)
  KBITFPL(JFLD)=KBITFPD(JFLD)
  KDOMFPL(JFLD)=KDOMFPD(JFLD)
  PLEVL  (JFLD)=PLEVD  (JFLD)
  DO JD=1,KDOMFPL(JFLD)
    KINDFPL(JD,JFLD)=KINDFPD(JD,JFLD)
  ENDDO
ENDDO


!*       2. INITIALIZE REQUESTS FOR EACH LEVEL TYPE (SPECTRAL OUTPUTS)
!           ----------------------------------------------------------


KSPAFPL=KSPAFP
DO JFLD=1,KSPAFPL
  KFLDAFPL(JFLD)=KFLDAFP(JFLD)
  PLEVAFPL(JFLD)=PLEVAFP(JFLD)
  KCSPAFPL(JFLD)=KCSPAFP(JFLD)
ENDDO

KSPDFPL=KSPDFP
DO JFLD=1,KSPDFPL
  KFLDDFPL(JFLD)=KFLDDFP(JFLD)
  PLEVDFPL(JFLD)=PLEVDFP(JFLD)
  KCSPDFPL(JFLD)=KCSPDFP(JFLD)
ENDDO



!*       3. INITIALIZE REQUESTS FOR EACH LEVEL TYPE (UNFITTED OUTPUTS)
!           ----------------------------------------------------------

DO JFLD=1,KAUXFPL
  KFLDFPXL(JFLD)=KFLDFPX(JFLD)
  PLEVFPXL(JFLD)=PLEVFPX(JFLD)
  KBITFPXL(JFLD)=KBITFPX(JFLD)
ENDDO

RETURN
END SUBROUTINE SUVFPOSL



