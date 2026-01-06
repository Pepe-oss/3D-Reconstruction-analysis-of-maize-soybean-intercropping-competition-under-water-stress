#UTF-8
#8/9/2022 0:29 start ---- chc

'''
参考：基于三维点云和集成学习的大田烟草株型特征识别，贾奥博
提取表型参数包括：
    株高：分离地面点云与植株点云后，由植株点云的z轴最高点减去地面点云z轴的平均值
    最小包围盒体积：植株点云在 X、Y、Z 坐标 轴最小值及最大值的 8 个点所构成的立方体的体积
    凸包体积：
    冠层投影包围盒面积：已实现
    体素体积(voxel体积)
    凸包直径
'''

import open3d as o3d
import numpy as np
from scipy.spatial import ConvexHull

def cross(a, b, c):
    return (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])

def dist(a,b):
    return (a[0]-b[0])*(a[0]-b[0])+(a[1]-b[1])*(a[1]-b[1])

class plant:
    def __init__(self, filepath):
        #pc:植株点云
        self.pc = o3d.io.read_point_cloud(filepath)

    ##株高
    def _height(self):
        mat = np.asarray(self.pc.points)
        z = mat[:,2]
        return max(z)
    
    ##voxel体积
    def _voxvol(self):
        v_size=0.5
        voxel_grid=o3d.geometry.VoxelGrid.create_from_point_cloud(self.pc,voxel_size=v_size)
        voxels=voxel_grid.get_voxels()

        return float(len(voxels))*0.5*0.5*0.5 
        
    ##投影面积   
    def _area_own(self):
        mat = np.asarray(self.pc.points)
        xy = mat[:,0:2]
        resolution = 0.5
        xmax = np.max(xy[:,0])
        xmin = np.min(xy[:,0])
        ymax = np.max(xy[:,1])
        ymin = np.min(xy[:,1])

        x_num = int(((xmax - xmin) // resolution) + 2)
        y_num = int(((ymax - ymin) // resolution) + 2)

        Mat = np.zeros([y_num,x_num])

        for i in range(x_num-2):
            x = np.where((xy[:,0]>=xmin+resolution*i) & (xy[:,0]<xmin+resolution*(i+1)))[0]
            x = xy[x,:]
            #print(i)
            if x.any() :
                for j in range(y_num-2):
                    y = np.where((x[:,1]>=ymin+resolution*j)&(x[:,1]<ymin+resolution*(j+1)))[0]
                    if y.any():
                        Mat[j+1,i+1] = 1
                    else:
                        continue
            else:
                continue
        
        return np.count_nonzero(Mat)*resolution*resolution

    ##覆盖率   
    def _coverage(self):
        mat = np.asarray(self.pc.points)
        xy = mat[:,0:2]
        center = np.mean(xy)
        resolution = 0.5
        xmax = np.max(xy[:,0])
        xmin = np.min(xy[:,0])
        ymax = np.max(xy[:,1])
        ymin = np.min(xy[:,1])

        x_num = int(((xmax - xmin) // resolution) + 2)
        y_num = int(((ymax - ymin) // resolution) + 2)

        Mat = np.zeros([y_num,x_num])

        for i in range(x_num-2):
            x = np.where((xy[:,0]>=xmin+resolution*i) & (xy[:,0]<xmin+resolution*(i+1)))[0]
            x = xy[x,:]
            #print(i)
            if x.any() :
                for j in range(y_num-2):
                    y = np.where((x[:,1]>=ymin+resolution*j)&(x[:,1]<ymin+resolution*(j+1)))[0]
                    if y.any():
                        Mat[j+1,i+1] = 1
                    else:
                        continue
            else:
                continue
        
        return np.count_nonzero(Mat)*resolution*resolution

    ##叶层最大宽在叶层高的位置
    def _MaxLeafLayer(self):
        mat = np.asarray(self.pc.points)
        hull = ConvexHull(mat[:,0:2])
        height = []
        for simplex in hull.simplices:
            height.append(mat[simplex,2])
        return np.max(height)

    ##投影凸包面积
    def _hullarea(self):
        mat = np.asarray(self.pc.points)  # 获得点云三维坐标
        point2d = np.c_[mat[:, 0], mat[:, 1]]  # 获取点云XY坐标

        ch2d = ConvexHull(point2d)  # 获取平面点云的凸多边形边界
        points = point2d[ch2d.vertices]  # 凸多边形每个顶点在二维平面的坐标

        sizep = len(points)
        if sizep < 3:
            return 0.0
        area = points[-1][0] * points[0][1] - points[0][0] * points[-1][1]
        for i in range(1, sizep):
            v = i - 1
            area += (points[v][0] * points[i][1])
            area -= (points[i][0] * points[v][1])
        return abs(0.5 * area)

    ##凸包直径
    def _hull_dia(self):
        mat = np.asarray(self.pc.points)  # 获得点云三维坐标
        point2d = np.c_[mat[:, 0], mat[:, 1]]  # 获取点云XY坐标

        ch2d = ConvexHull(point2d)  # 获取平面点云的凸多边形边界
        points = point2d[ch2d.vertices]  # 凸多边形每个顶点在二维平面的坐标
        
        q = 1
        n = len(points)-1
        ans = 0
        points[n] = points[0]
        for p in range(n):    
            while cross(points[p+1],points[q+1],points[p])>cross(points[p+1],points[q],points[p]):
                q = (q+1)%n
            ans = max(ans,max(dist(points[p],points[q]),dist(points[p+1],points[q+1])))
        
        return ans
    
    def calculate_all_phenotype(self):
        # 计算逻辑
        return {"height": self._height(), "voxvol": self._voxvol(),
                "area_own":self._area_own(),"coverage":self._coverage(),
                "MaxLeafLayer":self._MaxLeafLayer(),"hullarea":self._hullarea(),
                "hull_dia":self._hull_dia()}
    