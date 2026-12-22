# Expedition backpack

Realistic hiking and survival backpack for a third-person character. One mesh, one material, real-world scale. LOD0 to LOD3 are 19,588 / 9,794 / 4,896 / 2,937 triangles. Static mesh, not skinned.

| File | Use |
|---|---|
| `SM_ExpeditionBackpack_LODs.fbx` | LOD0 to LOD3 as one LOD group |
| `SM_ExpeditionBackpack.fbx` | LOD0 with five convex collision hulls (`UCX_`) |
| `ExpeditionBackpack.glb` | Same mesh with 2K textures built in, for viewers and other engines |
| `Textures/T_ExpeditionBackpack_BC.png` | 4K base color |
| `Textures/T_ExpeditionBackpack_N.png` | 4K normal, DirectX (green down), as Unreal expects |
| `Textures/T_ExpeditionBackpack_ORM.png` | 4K occlusion (R), roughness (G), metallic (B) |
| `Preview.png` | Render of the exported model |
| `Source/` | Blender Python that generates everything |

## Unreal import

1. Import an FBX as a **Static Mesh**. Set normals to **Import Normals and Tangents**. For the LOD file, turn on **Import Mesh LODs**.
2. `BC`: sRGB on. `N`: compression **Normalmap**, leave **Flip Green Channel** off. `ORM`: sRGB off, compression **Masks**.
3. In the material, wire ORM red to Ambient Occlusion, green to Roughness, and blue to Metallic.
4. Add a socket to an upper spine bone, then attach the mesh there. The pivot sits on the back panel between the shoulder blades, and the wearer faces -Y in Blender, which becomes +Y in Unreal. Bone axes differ, so line up the socket in its preview.

Buckles, sliders and other repeated hardware share UVs. For baked lighting, let Unreal generate a separate lightmap UV.
