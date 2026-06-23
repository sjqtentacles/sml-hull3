signature HULL3 =
sig
  type tri = int * int * int
  val convexHull : Mesh.mesh -> tri list
end
