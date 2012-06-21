SUBROUTINE print_field(KOUT, cd_name, pfield)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : L_EXPANDED_GRID,L_EXPANDED_GRID,RDINLAT  ,&
            &RDISLAT  ,RDIWLON  ,RDIELON
USE YOMARRAYS, ONLY : RLSMASK_ADJ,LSMASK   ,ALAT
USE COMRES   , ONLY : NDGL     ,NDLON    ,NLOEN    ,NLAT_PTR ,ARESOL


IMPLICIT NONE

INTEGER_M, intent(in)       :: KOUT
character*(*), intent(in) :: cd_name
REAL_B, intent(in)          :: pfield(:)


! === END OF INTERFACE BLOCK ===
INTEGER_M :: j, jlat, jlon, jz, k, i_grid_ptr
REAL_B :: zf(NDLON), zflon(NDLON), zlon, zlat, zresol
character*1 CL_sea(NDLON)

if ( RDINLAT < RDISLAT .or. RDIWLON > RDIELON ) return

write(KOUT,*)'PRINT_FIELD: Printing of field "'//cd_name//'" ...'
if (L_expanded_grid) then
  write(KOUT,*)'          Full Gaussian grid'
else
  write(KOUT,*)'          Reduced Gaussian grid'
endif

write(KOUT,'(1x,a,4f8.2)')&
     &'     Region: North, South, West, East =',&
     &RDINLAT, RDISLAT, RDIWLON, RDIELON

j = 0
do jlat = 1,NDGL
  i_grid_ptr = NLAT_PTR(jlat)

  zlat = ALAT(jlat)
  zresol = ARESOL(jlat)

  if (zlat >= RDISLAT .and. zlat <= RDINLAT) then
    jz = 0

    do jlon = 1,NLOEN(jlat)
      zlon = (jlon-1)*zresol
      if (zlon > 180) zlon = zlon - 360

      if (zlon >= RDIWLON .and. zlon <= RDIELON) then
        jz = jz+1
        zf(jz) = pfield(j + jlon)
        zflon(jz) = zlon

        if (RLSMASK_ADJ(i_grid_ptr + jlon) > 1) then
          CL_sea(jz) = 'I' ! An ice point
        else if (LSMASK(i_grid_ptr + jlon)) then
          CL_sea(jz) = ' ' ! Land point
        else
          CL_sea(jz) = 'S' ! A sea point
        endif
      endif
    enddo

    if (jz > 0) then
      write(KOUT,'(1x,a,f8.2,a,f8.2,a,f8.2,a,2f11.3)')&
       &'Latitude =',zlat,', Longitude range from ',&
       &zflon(1), ' to ', zflon(jz),&
       &', MIN/MAX=',&
       &minval(zf(1:jz)), maxval(zf(1:jz))
      write(KOUT,'((4(3f10.3,1x,a1)))')&
       &(zlat,zflon(k),zf(k),CL_sea(k),k=1,jz)
    endif
  endif

  j = j + NLOEN(jlat)
enddo

END SUBROUTINE print_field
