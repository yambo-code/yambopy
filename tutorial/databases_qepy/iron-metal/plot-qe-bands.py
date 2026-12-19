from qepy import Path,PwXML

# k-points map
npoints = 50
# High-symmetry points in crystal coordinates of the primitive cell of QE ibrav=3 (bcc)
path_kpoints = Path([ [[0.0, 0.0, 0.0 ],'G'],
                      [[1./2, 1./2, 1./2 ],'H'],
                      [[1./2, 0.0, -1./2 ],'N'],
                      [[0.0, 0.0, 0.0 ],'G'],
                      [[3./4, 1./4, -1./4 ],'P'],
                      [[1./2, 0.0, -1./2 ],'N']], [npoints,npoints,npoints,npoints,npoints])

# Class PwXML. QE database reading
xml = PwXML(prefix='pw',path='bands')

# Class PwXML. QE database reading
xml.plot_eigen(path_kpoints)
