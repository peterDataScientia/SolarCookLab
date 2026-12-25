import bpy, math, os, json, sys
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector
bpy.ops.object.select_all(action='SELECT')
bpy.ops.object.delete(use_global=False)
def mat(name,c,metal=0,rough=.3,glass=False):
 m=bpy.data.materials.new(name); m.diffuse_color=(*c,1); m.use_nodes=True
 p=m.node_tree.nodes.get('Principled BSDF'); p.inputs['Base Color'].default_value=(*c,1); p.inputs['Metallic'].default_value=metal; p.inputs['Roughness'].default_value=rough
 if glass: p.inputs['Transmission Weight' if 'Transmission Weight' in p.inputs else 'Transmission'].default_value=1
 return m
al=mat('Polished aluminium',(.65,.72,.78),.9,.19)
black=mat('Absorber',(.012,.015,.018),0,.85)
rock=mat('Rock storage',(.25,.32,.29),0,.8)
ins=mat('Insulation',(.78,.48,.12),0,.8)
glass=mat('Glazing',(.99,.99,1),0,.015,True)
# Clear glazing with a small reflective contribution for a schematic cutaway.
nt=glass.node_tree; p=nt.nodes.get('Principled BSDF'); out=nt.nodes.get('Material Output'); tr=nt.nodes.new('ShaderNodeBsdfTransparent'); mix=nt.nodes.new('ShaderNodeMixShader'); mix.inputs[0].default_value=.015; nt.links.new(tr.outputs[0],mix.inputs[1]); nt.links.new(p.outputs[0],mix.inputs[2]); nt.links.new(mix.outputs[0],out.inputs['Surface'])
# Procedural mineral texture, illustrative rather than measured.
nt=rock.node_tree; p=nt.nodes.get('Principled BSDF'); noise=nt.nodes.new('ShaderNodeTexNoise'); noise.inputs['Scale'].default_value=15; noise.inputs['Detail'].default_value=3; ramp=nt.nodes.new('ShaderNodeValToRGB'); ramp.color_ramp.elements[0].color=(.07,.12,.09,1); ramp.color_ramp.elements[1].color=(.27,.36,.25,1); nt.links.new(noise.outputs['Fac'],ramp.inputs[0]); nt.links.new(ramp.outputs[0],p.inputs['Base Color']); bump=nt.nodes.new('ShaderNodeBump'); bump.inputs['Strength'].default_value=.45; bump.inputs['Distance'].default_value=.035; nt.links.new(noise.outputs['Fac'],bump.inputs['Height']); nt.links.new(bump.outputs[0],p.inputs['Normal'])
white=mat('Studio',(.94,.94,.94),0,.65)
def cube(name,loc,dim,m,bevel=.035):
 bpy.ops.mesh.primitive_cube_add(size=1,location=loc); o=bpy.context.object; o.name=name; o.dimensions=dim
 bpy.ops.object.transform_apply(location=False,rotation=False,scale=True); o.data.materials.append(m)
 if bevel: b=o.modifiers.new('Rounded edges','BEVEL'); b.width=bevel; b.segments=3; b.harden_normals=False
 return o
cube('Base',(0,0,.13),(5,4,.26),al)
cube('Insulation',(0,0,.37),(4.8,3.8,.22),ins)
cube('Rock storage',(0,0,.67),(4.5,3.5,.38),rock)
cube('Absorber',(0,0,.89),(4.55,3.55,.06),black)
for x in [-2.4,2.4]: cube('Side wall',(x,0,1.2),(.2,4,2),al)
cube('Rear wall',(0,1.9,1.2),(4.6,.2,2),al)
cube('Front cutaway lip',(0,-1.9,.22),(4.6,.2,.44),al)
cube('Glass cover',(0,0,2.22),(4.65,3.65,.045),glass,.01)
r=cube('Reflector',(0,2.75,3.3),(4.8,.09,2.7),al); r.rotation_euler.x=math.radians(-35)
def cyl(name,z,r,d,m):
 bpy.ops.mesh.primitive_cylinder_add(vertices=96,radius=r,depth=d,location=(0,0,z)); o=bpy.context.object; o.name=name; o.data.materials.append(m)
 b=o.modifiers.new('Bevel','BEVEL'); b.width=.045; b.segments=4; b.harden_normals=False
cyl('Cooking pot',1.35,.85,.85,black); cyl('Lid',1.8,.9,.09,al); cyl('Knob',1.91,.16,.15,black)

def aim(o,p): o.rotation_euler=(Vector(p)-o.location).to_track_quat('-Z','Y').to_euler()
bpy.ops.object.camera_add(location=(8,-12,8)); cam=bpy.context.object; aim(cam,(0,.5,2.15)); cam.data.type='ORTHO'; cam.data.ortho_scale=12.8
s=bpy.context.scene; s.camera=cam
for loc,power,size in [((1,-5,9),1800,6),((-6,-1,6),1300,5),((3,6,8),2200,5)]:
 bpy.ops.object.light_add(type='AREA',location=loc); o=bpy.context.object; o.data.energy=power; o.data.shape='DISK'; o.data.size=size; aim(o,(0,0,1))
s.world.color=(.35,.35,.35)
s.render.film_transparent=True
s.use_nodes=True
nt=s.node_tree; nt.nodes.clear(); rl=nt.nodes.new('CompositorNodeRLayers'); alpha=nt.nodes.new('CompositorNodeAlphaOver'); alpha.inputs[1].default_value=(1,1,1,1); nt.links.new(rl.outputs['Image'],alpha.inputs[2]); out=nt.nodes.new('CompositorNodeComposite'); nt.links.new(alpha.outputs[0],out.inputs['Image'])
s.view_settings.view_transform='Standard'
s.render.engine='CYCLES'; s.cycles.samples=128; s.cycles.use_denoising=True
s.render.resolution_x=3600; s.render.resolution_y=2400; s.render.resolution_percentage=100
os.makedirs('illustrations/fig01/output',exist_ok=True)
s.render.filepath=os.path.abspath('illustrations/fig01/output/Fig01_3D_v03.png')
bpy.ops.wm.save_as_mainfile(filepath=os.path.abspath('illustrations/fig01/output/Fig01_3D_v03.blend'))
bpy.ops.render.render(write_still=True)

# Project physical anchor points onto the rendered image.
bpy.context.view_layer.update()
anchors={'Solar reflector':(0,2.75,3.3),'Glass cover':(-1.6,-1.82,2.22),'Cooking pot':(.7,-.4,1.4),'Absorber plate':(-1.4,-1.77,.89),'Rock thermal storage':(-1.2,-1.75,.67),'Insulation':(-1.1,-1.9,.37),'Outer casing':(2.5,-.7,.95)}
points={}
for name, xyz in anchors.items():
 v=world_to_camera_view(s,cam,Vector(xyz))
 points[name]=[v.x*3600,(1-v.y)*2400]
folder=os.path.abspath('illustrations/fig01/output')
with open(os.path.join(folder,'Fig01_anchors_v03.json'),'w') as fp: json.dump(points,fp,indent=2)
sys.path.insert(0,os.path.abspath('illustrations/fig01'))
from annotate_fig01 import annotate
annotate(folder)
