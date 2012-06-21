SUBROUTINE update_links( &
      cdsat, ipoolno, &
      len_pred, len_slev, len_mlev, len_body)

#include "tsmbkind.h"

USE yomdb
USE odbshared, ONLY : UNDEFDB_actual

implicit none
INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE

character(len=*), intent(in) :: cdsat
INTEGER_M, intent(in) :: ipoolno, len_pred, len_slev, len_mlev, len_body
INTEGER_M :: iversion, info(0), iret
REAL_B :: zinfo(0)

#include "openmp_obs.h"

iversion = 0
if (cdsat == 'atovs') iversion = 1
if (cdsat == 'ssmi')  iversion = 2
if (cdsat == 'rtovs') iversion = 3

if (iversion > 0) then
  iret = 0
  CALL getdb('SATLINKS', iversion, iret, &
             info, size(info), zinfo, size(zinfo), &
             -1, -1, ipoolno, -1, -1, -1)

  if (iret > 0) then
    if (iversion == 1) then
      CALL fill_links(iret, len_pred, MLNK_ATOVS2ATOVS_PRED)
    else if (iversion == 2) then
      CALL fill_links(iret, len_slev, MLNK_SSMI2SSMI_SLEV)
      CALL fill_links(iret, len_mlev, MLNK_SSMI2SSMI_MLEV)
      CALL fill_links(iret, len_body, MLNK_SSMI2SSMI_BODY)
    else if (iversion == 3) then
      CALL fill_links(iret, len_pred, MLNK_RTOVS2RTOVS_PRED)
      CALL fill_links(iret, len_slev, MLNK_RTOVS2RTOVS_SLEV)
      CALL fill_links(iret, len_mlev, MLNK_RTOVS2RTOVS_MLEV)
      CALL fill_links(iret, len_body, MLNK_RTOVS2RTOVS_BODY)
    endif
  endif

  CALL putdb('SATLINKS', iversion, iret, &
             info, size(info), zinfo, size(zinfo))
endif

CONTAINS

SUBROUTINE fill_links(irows, len_block, iaddr)
implicit none
INTEGER_M, intent(in) :: irows, len_block, iaddr(2)
INTEGER_M :: j
INTEGER_M, parameter :: ioffset = 1
INTEGER_M, parameter :: ilength = 2
if (iaddr(ioffset) == UNDEFDB_actual .or. iaddr(ilength) == UNDEFDB_actual) return
if (len_block >= 0) then
  MOBSU(1:irows, iaddr(ilength)) = len_block
  do j=1,irows
    MOBSU(j, iaddr(ioffset)) = (j-1) * len_block
  enddo
else
  MOBSU(1:irows, iaddr(ilength)) = 0
  MOBSU(1:irows, iaddr(ioffset)) = 0
endif

END SUBROUTINE fill_links

END SUBROUTINE update_links
