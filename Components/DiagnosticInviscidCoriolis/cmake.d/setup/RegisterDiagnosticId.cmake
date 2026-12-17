set(tags
  InviscidCoriolis
  )

include(RegisterTags)
quicc_register_tags(
  NAMESPACE "DiagnosticSolver/Id"
  BASECLASS "IDiagnosticScheme"
  COMMON_DIR "../Common"
  TAGS ${tags}
  REGISTRATOR registerAllInviscidCoriolis
  )
