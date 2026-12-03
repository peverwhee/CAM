!--------------------------------------------------------------------------------
! Ref:
!  Lopez-Puertas, M., Fabiano, F., Fomichev, V., Funke, B., and Marsh, D. R.:
!  An improved and extended parameterization of the CO2 15 um cooling in the middle
!  and upper atmosphere (CO2_cool_fort-1.0), Geosci. Model Dev., 17, 4401-4432,
!  https://doi.org/10.5194/gmd-17-4401-2024, 2024.
!--------------------------------------------------------------------------------
module nlte_extco2_cam

  use ppgrid,       only: pcols, pver, pverp
  use shr_kind_mod, only: r8 => shr_kind_r8
  use cam_logfile,  only: iulog
  use spmd_utils,   only: masterproc
  use cam_history,  only: add_default, addfld, outfld

  implicit none

  private
  public :: nlte_extco2_cam_init
  public :: nlte_extco2_cam_hrate

  real(r8) :: o1_mw_inv  = -huge(1.0_r8)       ! O molecular weight (inverse)
  real(r8) :: o2_mw_inv  = -huge(1.0_r8)       ! O2 molecular weight (inverse)
  real(r8) :: co2_mw_inv = -huge(1.0_r8)       ! CO2 molecular weight (inverse)
  real(r8) :: n2_mw_inv  = -huge(1.0_r8)       ! N2 molecular weight (inverse)

contains

  !------------------------------------------------------------------------------
  !------------------------------------------------------------------------------
  subroutine nlte_extco2_cam_init(co2_mw,n2_mw,o1_mw,o2_mw)
    use shr_kind_mod,  only: cl => shr_kind_cl
    use physconst,     only: cday
    use nlte_extco2,   only: nlte_extco2_init
    use cam_abortutils, only: endrun

    ! Input variables
    real(r8), intent(in) :: o1_mw     ! O molecular weight
    real(r8), intent(in) :: o2_mw     ! O2 molecular weight
    real(r8), intent(in) :: co2_mw    ! CO2 molecular weight
    real(r8), intent(in) :: n2_mw     ! N2 molecular weight

    character(len=cl) :: errmsg
    integer :: errflg

    call nlte_extco2_init(cday, errmsg, errflg)
    if (errflg /= 0) then
       call endrun('nlte_extco2_cam_init: '//trim(errmsg))
    end if

    call addfld ('QCO2ext',   (/ 'lev' /), 'A','K/s','Extended CO2 cooling')
    call addfld ('TCO2ext',   (/ 'lev' /), 'A','K','Temp used in Extended CO2 cooling')
    call addfld ('PCO2ext',   (/ 'lev' /), 'A','hPa','Press used in Extended CO2 cooling')
    call addfld ('CO2_ext',   (/ 'lev' /), 'A','mol/mol','CO2 vmr used in Extended CO2 cooling')
    call addfld ('N2_ext',    (/ 'lev' /), 'A','mol/mol','N2 vmr used in Extended CO2 cooling')
    call addfld ('O_ext',     (/ 'lev' /), 'A','mol/mol','O vmr used in Extended CO2 cooling')
    call addfld ('O2_ext',    (/ 'lev' /), 'A','mol/mol','O2 vmr used in Extended CO2 cooling')

  end subroutine nlte_extco2_cam_init

  !------------------------------------------------------------------------------
  !------------------------------------------------------------------------------
  subroutine nlte_extco2_cam_hrate(lchnk, ncol, temp, pres, co2mmr, n2mmr, ommr, o2mmr, &
                               nlte_use_extco2, co2cooling)
    use air_composition, only: mbarv
    use nlte_extco2,     only: nlte_extco2_run
    use shr_kind_mod,    only: cl => shr_kind_cl
    use cam_abortutils,  only: endrun

    ! Input variables
    integer, intent(in) :: ncol           ! number of atmospheric columns
    integer, intent(in) :: lchnk          ! chunk identifier

    real(r8), intent(in) :: temp(:,:)     ! temperature (K)
    real(r8), intent(in) :: pres(:,:)     ! pressure (Pa)
    real(r8), intent(in) :: co2mmr(:,:)   ! CO2 mass mixing ratio
    real(r8), intent(in) :: n2mmr(:,:)    ! N2 mass mixing ratio
    real(r8), intent(in) :: ommr(:,:)     ! O mass mixing ratio
    real(r8), intent(in) :: o2mmr(:,:)    ! O2 mass mixing ratio
    logical,  intent(in) :: nlte_use_extco2

    ! Output
    real(r8), intent(out) :: co2cooling(:,:)   ! K sec-1

    ! Local vars
    integer :: errflg
    character(len=cl) :: errmsg

    real(r8) :: tempout(pcols,pver)
    real(r8) :: presout(pcols,pver)
    real(r8) :: co2_out(pcols,pver)
    real(r8) :: n2_out(pcols,pver)
    real(r8) :: o_out(pcols,pver)
    real(r8) :: o2_out(pcols,pver)

    call nlte_extco2_run(ncol, pver, pverp, nlte_use_extco2, mbarv(:ncol,:,lchnk), temp(:ncol,:), pres(:ncol,:), &
                         co2mmr(:ncol,:), n2mmr(:ncol,:), ommr(:ncol,:), o2mmr(:ncol,:), co2cooling(:ncol,:),    &
                         tempout(:ncol,:), presout(:ncol,:), co2_out(:ncol,:), o_out(:ncol,:), o2_out(:ncol,:),  &
                         n2_out(:ncol,:), errmsg, errflg)

    if (errflg /= 0) then
       call endrun('nlte_extco2_cam_hrate: '//trim(errmsg))
    end if

    call outfld ('QCO2ext', co2cooling(:ncol,:), ncol, lchnk)
    call outfld ('TCO2ext', tempout(:ncol,:), ncol, lchnk)
    call outfld ('PCO2ext', presout(:ncol,:), ncol, lchnk)
    call outfld ('CO2_ext', co2_out(:ncol,:), ncol, lchnk)
    call outfld ('O_ext',   o_out(:ncol,:),   ncol, lchnk)
    call outfld ('O2_ext',  o2_out(:ncol,:),  ncol, lchnk)
    call outfld ('N2_ext',  n2_out(:ncol,:),  ncol, lchnk)

  end subroutine nlte_extco2_cam_hrate

end module nlte_extco2_cam
