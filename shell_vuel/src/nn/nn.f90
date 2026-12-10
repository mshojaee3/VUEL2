module nn
  use kinds, only: wp
  use nn_linear, only: linear_t
  use nn_mlp, only: mlp_t
  use nn_activation, only: ACT_LINEAR, ACT_SOFTPLUS, ACT_SQUAREPLUS, &
                           act_from_name, act_name
  implicit none
  private
  public :: wp, linear_t, mlp_t
  public :: ACT_LINEAR, ACT_SOFTPLUS, ACT_SQUAREPLUS
  public :: act_from_name, act_name

end module
