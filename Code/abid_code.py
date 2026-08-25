import numpy as np
from tqdm.auto import tqdm
import plotly.graph_objects as go
from scipy.spatial import cKDTree

def abid(X,i,k,idx=None,raw=False):
	"""
	Computed the ABID LID estimate for a data point X[i] using either
	- the k nearest neighbors (k is an integer)
	- the m nearest neighbors within a radius k (k is a float)
	Neighbors with a distance of 0 to the query are ignored.
	If an index for the dataset X is provided, it will be used instead
	of computing the neighbors by bruteforce.
	If `raw` is set to True, will compute the RABID LID estimate instead.
	
	Parameters
	----------
	X : np.ndarray
		The data set
	i : int
		The index of the data point to compute the LID for
	k : int or float
		The number of neighbors to consider (if int) or the radius (if float)
	idx : cKDTree
		A cKDTree index for the dataset X. If None, a bruteforce search
		will be performed.
	raw : bool
		If True, will compute the RABID LID estimate instead of the
		standard LID estimate.
	Returns
	-------
	float
		The LID estimate for the data point X[i]
	"""
	# Get neighborhood indices
	if type(k) in [int,np.int32,np.int64]:
		if idx is None: nn = np.argsort(np.linalg.norm(X-X[i],axis=1))[1:k+1]
		else: nn = idx.query(X[i],k+1)[1][1:k+1]
	elif type(k) in [float,np.float32,np.float64]:
		if idx is None: nn = np.where(np.linalg.norm(X-X[i],axis=1) < k)[0]
		else: nn = idx.query_ball_point(X[i],k)
	# Translate neighbors to be centered at the point of interest
	neighbors = X[nn]-X[i]
	# Normalize neighbors and discard neighbors at distance 0
	neighbor_norms = np.linalg.norm(neighbors,axis=1)
	neighbors = neighbors[neighbor_norms > 0] / neighbor_norms[neighbor_norms > 0][:,None]
	# For the formula we need the neighborhood size
	k = neighbors.shape[0]
	if neighbors.shape[0] <= neighbors.shape[1]:
		# Compute the cosines between neighbors (dot product for normalized vecs)
		cosines = neighbors.dot(neighbors.T)
		ssq_eigvals = np.sum(np.square(cosines))
	else: # Alternative formula that is computationally more efficient
		# This matrix has the same sum of squared eigenvalues as the cosine matrix
		mat = neighbors.T.dot(neighbors)
		ssq_eigvals = np.sum(np.square(mat))
	# Compute the LID estimate
	if raw: return (k**2-k)/(ssq_eigvals-k)
	else: return k**2 / ssq_eigvals
def rabid(X,i,k,idx=None):
	"""
	Alias for `abid` with `raw=True`.
	See `abid` for more details.
	"""
	return abid(X,i,k,idx=idx,raw=True)

def abids(X,k,idx=None,raw=False):
	"""
	Compute the ABID LID estimates for all points in the dataset X.
	
	Parameters
	----------
	X : np.ndarray
		The data set
	k : int or float
		The number of neighbors to consider (if int) or the radius (if float)
	idx : cKDTree
		A cKDTree index for the dataset X. If None, a bruteforce search
		will be performed.
	raw : bool
		If True, will compute the RABID LID estimate instead of the
		standard LID estimate.
	Returns
	-------
	float
		The LID estimate for all points in X
	"""
	return np.array([
		abid(X,i,k,idx=idx,raw=raw)
		for i in tqdm(
			range(X.shape[0]),
			desc=f"Computing {'RABID' if raw else 'ABID'} LID estimates @ {k}",
		)
	])
def rabids(X,k,idx=None):
	"""
	Alias for `abids` with `raw=True`.
	See `abids` for more details.
	"""
	return abids(X,k,idx=idx,raw=True)


def abids(X, k, idx=None, raw=False):
    """
    Compute the ABID LID estimates for all points in the dataset X.

    Parameters
    ----------
    X : np.ndarray
        The data set
    k : int or float
        The number of neighbors to consider (if int) or the radius (if float)
    idx : cKDTree
        A cKDTree index for the dataset X. If None, a bruteforce search
        will be performed.
    raw : bool
        If True, will compute the RABID LID estimate instead of the
        standard LID estimate.
    Returns
    -------
    float
        The LID estimate for all points in X
    """
    return np.array([
        abid(X, i, k, idx=idx, raw=raw)
        for i in range(X.shape[0])
    ])

# Parameters
n_data = 5000
n_dim = 20
# Sample uniform ball
data = np.random.normal(0,1,(n_data,n_dim))
data /= np.linalg.norm(data, axis=1, keepdims=True)
data *= np.random.sample((n_data,1))**(1/n_dim)
abids ( data, k = 300, idx = None, raw = True)

# Create index on the data for faster neighborhood computation
tree = cKDTree(data)
# Compute LID values and display
go.Figure([
	go.Histogram(
		x=abids(data,k,idx=tree,raw=raw),
		opacity=.7,
		name=f"{t} @ {k}",
		histnorm="probability density",
	)
	for t,k,raw in [
		("ABID",10,False),
		("RABID",10,True),
		("ABID",200,False),
		("RABID",200,True)
	]
], layout_barmode="overlay").show()

