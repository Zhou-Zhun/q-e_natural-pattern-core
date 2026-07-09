!
! Copyright (C) 2001-2003 PWSCF group
! This file is distributed under the terms of the
! GNU General Public License. See the file `License'
! in the root directory of the present distribution,
! or http://www.gnu.org/copyleft/gpl.txt .
!
!---------------------------------------------------------------------
subroutine set_irr_new (xq, u, npert, nirr, eigen)
  !---------------------------------------------------------------------
  !! This experimental version uses the natural Cartesian displacement
  !! basis and keeps all \(3N\) perturbations in a single closed block.
  !
  !     Original routine was from C. Bungaro.
  !     Revised Oct. 1995 by Andrea Dal Corso.
  !     April 1997: parallel stuff added (SdG)
  !
  USE io_global,  ONLY : stdout
  USE kinds, ONLY : DP
  USE ions_base, ONLY : nat
  USE modes, ONLY : num_rap_mode, name_rap_mode
  USE control_ph, ONLY : search_sym

  USE mp, ONLY : mp_bcast
  USE io_global, ONLY : ionode_id
  USE mp_images, ONLY : intra_image_comm

  USE lr_symm_base, ONLY : nsymq, minus_q, irotmq, gi, gimq

  IMPLICIT NONE
  !
  REAL(DP), INTENT(IN) :: xq(3)
  !! input: the q point, kept for interface compatibility.

  COMPLEX(DP), INTENT(OUT) :: u(3*nat, 3*nat)

  INTEGER, INTENT(OUT) :: npert(3*nat), nirr

  REAL(DP), INTENT(OUT) :: eigen(3*nat)

  INTEGER :: imode
  ! counter on modes

  u = (0.d0, 0.d0)
  DO imode = 1, 3 * nat
     u(imode, imode) = (1.d0, 0.d0)
  ENDDO

  eigen = 0.d0
  npert = 0
  nirr = 1
  npert(1) = 3 * nat

  IF (search_sym) THEN
     DO imode = 1, 3 * nat
        num_rap_mode(imode) = 1
        name_rap_mode(imode) = 'A'
     ENDDO
  ELSE
     num_rap_mode = 0
     name_rap_mode = ' '
  ENDIF

  WRITE(stdout, '(/,5x,"Using natural displacement patterns in one full block")')

  !
  ! parallel stuff: first node broadcasts everything to all nodes
  !
  CALL mp_bcast (gi, ionode_id, intra_image_comm)
  CALL mp_bcast (gimq, ionode_id, intra_image_comm)
  CALL mp_bcast (u, ionode_id, intra_image_comm)
  CALL mp_bcast (nsymq, ionode_id, intra_image_comm)
  CALL mp_bcast (npert, ionode_id, intra_image_comm)
  CALL mp_bcast (nirr, ionode_id, intra_image_comm)
  CALL mp_bcast (irotmq, ionode_id, intra_image_comm)
  CALL mp_bcast (minus_q, ionode_id, intra_image_comm)
  CALL mp_bcast (num_rap_mode, ionode_id, intra_image_comm)
  CALL mp_bcast (name_rap_mode, ionode_id, intra_image_comm)

  RETURN
end subroutine set_irr_new
