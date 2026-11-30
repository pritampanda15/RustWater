import React, { useEffect, useMemo, useRef, useState } from 'react';
import * as THREE from 'three';
import { OrbitControls } from 'three/examples/jsm/controls/OrbitControls.js';
import { Compass, Eye, Hexagon, Maximize2, Plus, RotateCcw, Sparkles } from 'lucide-react';
import type {
  AnalysisResult,
  GrowthVectorSuggestion,
  HydrationSite,
  InteractionProfile,
  LigandStructure,
  ProbeState,
  SelectivityDiffReport,
  TypedInteraction,
  ViewerLayers,
} from '../types';
import { interactionColorHex, siteColorHex } from '../types';
import { buildIsosurfaceGeometry, selectScalarField } from '../utils/isosurface';
import { buildProteinCartoonGeometry } from '../utils/cartoon';

interface Viewport3DProps {
  result: AnalysisResult;
  selectedSiteId: number | null;
  onSelectSite: (id: number | null) => void;
  onInspectWater: (id: number) => void;
  onShowcaseLigand: (idx: number) => void;
  onInspectLigand: (idx: number) => void;
  onHideLigand: () => void;
  onUploadLigand: (file: File) => void;
  layers: ViewerLayers;
  probe: ProbeState;
  activeLigand: LigandStructure | null;
  interactionProfile: InteractionProfile | null;
  hoveredInteraction: TypedInteraction | null;
  growthVectors: GrowthVectorSuggestion[];
  selectedVectorRank: number | null;
  selectivityReport: SelectivityDiffReport | null;
  focusRequest: { center: [number, number, number]; distance?: number; nonce: number } | null;
}

interface ProjectedLabel {
  id: number;
  label: string;
  dg: number;
  x: number;
  y: number;
  color: string;
  selected: boolean;
  visible: boolean;
}

const ELEMENT_COLORS: Record<string, number> = {
  C: 0x64748b,
  N: 0x38bdf8,
  O: 0xf87171,
  S: 0xfacc15,
  P: 0xfb923c,
  F: 0x4ade80,
  CL: 0x22c55e,
};

export const Viewport3D: React.FC<Viewport3DProps> = ({
  result,
  selectedSiteId,
  onSelectSite,
  onInspectWater,
  onShowcaseLigand,
  onInspectLigand,
  onHideLigand,
  onUploadLigand,
  layers,
  probe,
  activeLigand,
  interactionProfile,
  hoveredInteraction,
  growthVectors,
  selectedVectorRank,
  selectivityReport,
  focusRequest,
}) => {
  const containerRef = useRef<HTMLDivElement>(null);
  const ligandUploadRef = useRef<HTMLInputElement>(null);
  const [hoveredSite, setHoveredSite] = useState<HydrationSite | null>(null);
  const [labels, setLabels] = useState<ProjectedLabel[]>([]);

  // Smooth camera transition ref
  const camAnimRef = useRef<{
    targetEnd: THREE.Vector3;
    posEnd: THREE.Vector3;
    active: boolean;
  }>({ targetEnd: new THREE.Vector3(), posEnd: new THREE.Vector3(), active: false });

  // Callback refs to keep Three.js listeners fresh without recreating WebGL context
  const onInspectWaterRef = useRef(onInspectWater);
  const onInspectLigandRef = useRef(onInspectLigand);
  const probeRef = useRef(probe);
  onInspectWaterRef.current = onInspectWater;
  onInspectLigandRef.current = onInspectLigand;
  probeRef.current = probe;

  // Three.js scene refs
  const sceneRef = useRef<THREE.Scene | null>(null);
  const cameraRef = useRef<THREE.PerspectiveCamera | null>(null);
  const controlsRef = useRef<OrbitControls | null>(null);
  const rendererRef = useRef<THREE.WebGLRenderer | null>(null);

  // Layer groups
  const groupsRef = useRef<{
    cartoon: THREE.Group;
    tube: THREE.Group;
    sidechains: THREE.Group;
    sites: THREE.Group;
    contacts: THREE.Group;
    gridBox: THREE.Group;
    isosurface: THREE.Group;
    ligand: THREE.Group;
    designOverlay: THREE.Group;
    selectionRing: THREE.Mesh;
  } | null>(null);

  const siteMeshesRef = useRef<Map<number, THREE.Mesh>>(new Map());
  const unhappyGlowsRef = useRef<
    {
      coreMat: THREE.MeshPhysicalMaterial;
      innerHalo: THREE.Mesh;
      innerBaseScale: number;
      glowSprite: THREE.Sprite;
      spriteBaseScale: number;
      phase: number;
    }[]
  >([]);
  const glowTextureRef = useRef<THREE.CanvasTexture | null>(null);
  const sitesRef = useRef<HydrationSite[]>(result.sites);
  const selectedIdRef = useRef<number | null>(selectedSiteId);
  const showLabelsRef = useRef<boolean>(layers.siteLabels);

  sitesRef.current = result.sites;
  selectedIdRef.current = selectedSiteId;
  showLabelsRef.current = layers.siteLabels;

  const pocketCenter = useMemo(() => {
    const c = result.config.center;
    if (c) return new THREE.Vector3(c[0], c[1], c[2]);
    const o = result.grid.meta.origin;
    const d = result.grid.meta.dims;
    const s = result.grid.meta.spacing;
    return new THREE.Vector3(
      o[0] + 0.5 * d[0] * s,
      o[1] + 0.5 * d[1] * s,
      o[2] + 0.5 * d[2] * s
    );
  }, [result]);

  // Initialize Three.js WebGL scene once
  useEffect(() => {
    const el = containerRef.current;
    if (!el) return;

    const scene = new THREE.Scene();
    scene.fog = new THREE.FogExp2(0x070b14, 0.014);
    sceneRef.current = scene;

    const camera = new THREE.PerspectiveCamera(42, el.clientWidth / el.clientHeight, 0.1, 300);
    camera.position.set(pocketCenter.x + 15, pocketCenter.y + 10, pocketCenter.z + 18);
    cameraRef.current = camera;

    const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, powerPreference: 'high-performance' });
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    renderer.setSize(el.clientWidth, el.clientHeight);
    renderer.toneMapping = THREE.ACESFilmicToneMapping;
    renderer.toneMappingExposure = 1.15;
    el.appendChild(renderer.domElement);
    rendererRef.current = renderer;

    const controls = new OrbitControls(camera, renderer.domElement);
    controls.target.copy(pocketCenter);
    controls.enableDamping = true;
    controls.dampingFactor = 0.07;
    controls.minDistance = 4;
    controls.maxDistance = 85;
    controls.update();
    controlsRef.current = controls;

    // 3-point scientific studio lighting
    scene.add(new THREE.AmbientLight(0xcbd5e1, 0.72));
    const keyLight = new THREE.DirectionalLight(0xffffff, 1.35);
    keyLight.position.set(28, 36, 30);
    scene.add(keyLight);
    const rimLight = new THREE.DirectionalLight(0x38bdf8, 0.75);
    rimLight.position.set(-24, 10, -24);
    scene.add(rimLight);
    const fillLight = new THREE.DirectionalLight(0xfb7185, 0.35);
    fillLight.position.set(10, -25, 16);
    scene.add(fillLight);

    const cartoon = new THREE.Group();
    const tube = new THREE.Group();
    const sidechains = new THREE.Group();
    const sites = new THREE.Group();
    const contacts = new THREE.Group();
    const gridBox = new THREE.Group();
    const isosurface = new THREE.Group();
    const ligand = new THREE.Group();
    const designOverlay = new THREE.Group();

    const ringGeom = new THREE.TorusGeometry(1.18, 0.07, 16, 48);
    const ringMat = new THREE.MeshBasicMaterial({ color: 0x22d3ee, transparent: true, opacity: 0.95 });
    const selectionRing = new THREE.Mesh(ringGeom, ringMat);
    selectionRing.visible = false;

    scene.add(
      cartoon,
      tube,
      sidechains,
      sites,
      contacts,
      gridBox,
      isosurface,
      ligand,
      designOverlay,
      selectionRing
    );
    groupsRef.current = {
      cartoon,
      tube,
      sidechains,
      sites,
      contacts,
      gridBox,
      isosurface,
      ligand,
      designOverlay,
      selectionRing,
    };

    // Raycasting for hover & click
    const raycaster = new THREE.Raycaster();
    const pointer = new THREE.Vector2();
    let pointerDownPos = { x: 0, y: 0 };

    const updatePointer = (ev: PointerEvent) => {
      const rect = renderer.domElement.getBoundingClientRect();
      pointer.x = ((ev.clientX - rect.left) / rect.width) * 2 - 1;
      pointer.y = -((ev.clientY - rect.top) / rect.height) * 2 + 1;
    };

    const onPointerDown = (ev: PointerEvent) => {
      pointerDownPos = { x: ev.clientX, y: ev.clientY };
    };

    const onPointerMove = (ev: PointerEvent) => {
      updatePointer(ev);
      raycaster.setFromCamera(pointer, camera);
      const meshes = Array.from(siteMeshesRef.current.values());
      const hits = raycaster.intersectObjects(meshes, false);
      if (hits.length > 0) {
        const siteId = hits[0].object.userData.siteId as number;
        const found = sitesRef.current.find((s) => s.id === siteId) || null;
        setHoveredSite(found);
        renderer.domElement.style.cursor = 'pointer';
        return;
      }
      setHoveredSite(null);
      if (groupsRef.current && groupsRef.current.ligand.children.length > 0) {
        const ligHits = raycaster.intersectObjects(groupsRef.current.ligand.children, false);
        if (ligHits.length > 0 && probeRef.current.mode === 'ligand') {
          renderer.domElement.style.cursor = 'pointer';
          return;
        }
      }
      renderer.domElement.style.cursor = 'grab';
    };

    const onPointerUp = (ev: PointerEvent) => {
      const dist = Math.hypot(ev.clientX - pointerDownPos.x, ev.clientY - pointerDownPos.y);
      if (dist > 5) return; // Was an orbit drag
      updatePointer(ev);
      raycaster.setFromCamera(pointer, camera);
      const meshes = Array.from(siteMeshesRef.current.values());
      const hits = raycaster.intersectObjects(meshes, false);
      if (hits.length > 0) {
        const siteId = hits[0].object.userData.siteId as number;
        onSelectSite(siteId);
        onInspectWaterRef.current(siteId);
        return;
      }
      if (groupsRef.current && probeRef.current.mode === 'ligand') {
        const ligHits = raycaster.intersectObjects(groupsRef.current.ligand.children, false);
        if (ligHits.length > 0) {
          onInspectLigandRef.current(probeRef.current.ligandIndex);
        }
      }
    };

    const onWheelOrDrag = () => {
      camAnimRef.current.active = false;
    };
    controls.addEventListener('start', onWheelOrDrag);

    renderer.domElement.addEventListener('pointerdown', onPointerDown);
    renderer.domElement.addEventListener('pointermove', onPointerMove);
    renderer.domElement.addEventListener('pointerup', onPointerUp);

    // Resize observer
    const ro = new ResizeObserver(() => {
      if (!el) return;
      const w = el.clientWidth;
      const h = el.clientHeight;
      if (w > 0 && h > 0) {
        camera.aspect = w / h;
        camera.updateProjectionMatrix();
        renderer.setSize(w, h);
      }
    });
    ro.observe(el);

    // Animation loop + projected 2D labels
    let animId = 0;
    const clock = new THREE.Clock();
    const tmpV = new THREE.Vector3();
    let frameCounter = 0;

    const animate = () => {
      animId = requestAnimationFrame(animate);
      const elapsed = clock.getElapsedTime();

      // Smooth camera interpolation toward focused water/ligand interaction viewpoint
      if (camAnimRef.current.active) {
        controls.target.lerp(camAnimRef.current.targetEnd, 0.12);
        camera.position.lerp(camAnimRef.current.posEnd, 0.12);
        if (
          controls.target.distanceTo(camAnimRef.current.targetEnd) < 0.04 &&
          camera.position.distanceTo(camAnimRef.current.posEnd) < 0.06
        ) {
          camAnimRef.current.active = false;
        }
      }

      controls.update();

      // Brisk glowing red blink on unhappy hydration sites (core emissive + additive red bloom aura)
      for (const item of unhappyGlowsRef.current) {
        const wave = 0.5 + 0.5 * Math.sin(elapsed * 7.5 + item.phase);
        const glow = Math.pow(wave, 1.25);

        item.coreMat.emissiveIntensity = 0.35 + glow * 1.15;

        const innerScale = item.innerBaseScale * (0.96 + 0.24 * glow);
        item.innerHalo.scale.setScalar(innerScale);
        (item.innerHalo.material as THREE.MeshBasicMaterial).opacity = 0.14 + 0.34 * glow;

        const spriteScale = item.spriteBaseScale * (0.90 + 0.38 * glow);
        item.glowSprite.scale.set(spriteScale, spriteScale, 1);
        (item.glowSprite.material as THREE.SpriteMaterial).opacity = 0.42 + 0.56 * glow;
      }

      // Billboard selection ring toward camera
      if (groupsRef.current?.selectionRing.visible) {
        groupsRef.current.selectionRing.quaternion.copy(camera.quaternion);
      }

      renderer.render(scene, camera);

      // Update projected crisp DOM labels every 2nd frame for ultra-smooth 60fps
      frameCounter++;
      if (showLabelsRef.current && frameCounter % 2 === 0) {
        const w = el.clientWidth;
        const h = el.clientHeight;
        const nextLabels: ProjectedLabel[] = sitesRef.current.map((s) => {
          tmpV.set(s.center[0], s.center[1], s.center[2]);
          tmpV.project(camera);
          const visible = tmpV.z > -1 && tmpV.z < 1;
          return {
            id: s.id,
            label: s.label,
            dg: s.delta_g,
            x: (tmpV.x * 0.5 + 0.5) * w,
            y: (-tmpV.y * 0.5 + 0.5) * h,
            color: siteColorHex(s.classification),
            selected: s.id === selectedIdRef.current,
            visible,
          };
        });
        setLabels(nextLabels);
      }
    };
    animate();

    return () => {
      cancelAnimationFrame(animId);
      ro.disconnect();
      renderer.domElement.removeEventListener('pointerdown', onPointerDown);
      renderer.domElement.removeEventListener('pointermove', onPointerMove);
      renderer.domElement.removeEventListener('pointerup', onPointerUp);
      controls.dispose();
      renderer.dispose();
      if (renderer.domElement.parentNode === el) {
        el.removeChild(renderer.domElement);
      }
    };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, []);

  // Rebuild solute protein backbone, sidechains, hydration sites, and grid box when `result` changes
  useEffect(() => {
    const groups = groupsRef.current;
    if (!groups) return;

    clearGroup(groups.cartoon);
    clearGroup(groups.tube);
    clearGroup(groups.sidechains);
    clearGroup(groups.sites);
    clearGroup(groups.gridBox);
    siteMeshesRef.current.clear();
    unhappyGlowsRef.current = [];
    if (!glowTextureRef.current) {
      glowTextureRef.current = createRedGlowTexture();
    }

    // 1a) Secondary-Structure Cartoon Ribbon (Helices, Beta-Sheet Arrows, Coils)
    const cartoonGeom = buildProteinCartoonGeometry(result.solute_atoms);
    if (cartoonGeom) {
      const cartoonMat = new THREE.MeshPhysicalMaterial({
        vertexColors: true,
        roughness: 0.34,
        metalness: 0.08,
        clearcoat: 0.45,
        clearcoatRoughness: 0.25,
        transparent: true,
        opacity: 0.86,
        side: THREE.DoubleSide,
      });
      groups.cartoon.add(new THREE.Mesh(cartoonGeom, cartoonMat));
    }

    // 1b) Smooth Backbone CA Tube (alternative minimal representation)
    const caAtoms = result.solute_atoms
      .filter((a) => a.name === 'CA')
      .sort((a, b) =>
        a.chain_id === b.chain_id ? a.res_seq - b.res_seq : a.chain_id.localeCompare(b.chain_id)
      );

    const segments: THREE.Vector3[][] = [];
    let currentSeg: THREE.Vector3[] = [];
    for (let i = 0; i < caAtoms.length; i++) {
      const p = new THREE.Vector3(...caAtoms[i].pos);
      if (currentSeg.length === 0) {
        currentSeg.push(p);
      } else {
        const prev = currentSeg[currentSeg.length - 1];
        if (
          caAtoms[i].chain_id === caAtoms[i - 1].chain_id &&
          prev.distanceTo(p) <= 4.8 &&
          caAtoms[i].res_seq - caAtoms[i - 1].res_seq <= 2
        ) {
          currentSeg.push(p);
        } else {
          if (currentSeg.length >= 2) segments.push(currentSeg);
          currentSeg = [p];
        }
      }
    }
    if (currentSeg.length >= 2) segments.push(currentSeg);

    const ribbonMat = new THREE.MeshPhysicalMaterial({
      color: 0x475569,
      roughness: 0.45,
      metalness: 0.15,
      transparent: true,
      opacity: 0.72,
    });
    for (const seg of segments) {
      const curve = new THREE.CatmullRomCurve3(seg);
      const tube = new THREE.TubeGeometry(curve, seg.length * 10, 0.34, 12, false);
      groups.tube.add(new THREE.Mesh(tube, ribbonMat));
    }

    // 2) Pocket Sidechains & Heavy Atoms (sticks + subtle atom spheres)
    const pocketAtoms = result.solute_atoms.filter((a) => a.is_pocket);
    const byRes = new Map<string, typeof pocketAtoms>();
    for (const a of pocketAtoms) {
      const key = `${a.chain_id}:${a.res_seq}`;
      const list = byRes.get(key) || [];
      list.push(a);
      byRes.set(key, list);
    }

    const atomGeom = new THREE.SphereGeometry(0.20, 10, 10);
    const bondGeom = new THREE.CylinderGeometry(0.085, 0.085, 1, 8);
    const matCache = new Map<number, THREE.MeshStandardMaterial>();
    const getMat = (hex: number) => {
      let m = matCache.get(hex);
      if (!m) {
        m = new THREE.MeshStandardMaterial({
          color: hex,
          roughness: 0.42,
          metalness: 0.12,
        });
        matCache.set(hex, m);
      }
      return m;
    };

    const up = new THREE.Vector3(0, 1, 0);
    for (const resAtoms of byRes.values()) {
      for (let i = 0; i < resAtoms.length; i++) {
        const a = resAtoms[i];
        const col = ELEMENT_COLORS[a.element.toUpperCase()] ?? 0x94a3b8;
        const sphere = new THREE.Mesh(atomGeom, getMat(col));
        sphere.position.set(a.pos[0], a.pos[1], a.pos[2]);
        groups.sidechains.add(sphere);

        for (let j = i + 1; j < resAtoms.length; j++) {
          const b = resAtoms[j];
          const pa = new THREE.Vector3(...a.pos);
          const pb = new THREE.Vector3(...b.pos);
          const d = pa.distanceTo(pb);
          if (d > 0.6 && d < 1.92) {
            const mid = pa.clone().add(pb).multiplyScalar(0.5);
            const dir = pb.clone().sub(pa).normalize();
            const cyl = new THREE.Mesh(bondGeom, getMat(0x64748b));
            cyl.position.copy(mid);
            cyl.scale.set(1, d, 1);
            cyl.quaternion.setFromUnitVectors(up, dir);
            groups.sidechains.add(cyl);
          }
        }
      }
    }

    // 3) Hydration Site Spheres + Luminous Additive Red Blinking Glow for Unhappy Sites
    const baseSphere = new THREE.SphereGeometry(1.0, 28, 28);
    const haloSphere = new THREE.SphereGeometry(1.0, 20, 20);

    for (let sIdx = 0; sIdx < result.sites.length; sIdx++) {
      const site = result.sites[sIdx];
      const isUnhappy = site.classification === 'unhappy';
      const hex = new THREE.Color(isUnhappy ? '#ff2442' : siteColorHex(site.classification));
      const r = 0.48 + 0.36 * Math.min(1, site.occupancy);
      const mat = new THREE.MeshPhysicalMaterial({
        color: hex,
        emissive: isUnhappy ? new THREE.Color('#ff0a2b') : hex,
        emissiveIntensity: isUnhappy ? 0.85 : 0.18,
        roughness: isUnhappy ? 0.14 : 0.18,
        metalness: 0.06,
        clearcoat: 0.9,
        clearcoatRoughness: 0.12,
      });
      const mesh = new THREE.Mesh(baseSphere, mat);
      mesh.position.set(site.center[0], site.center[1], site.center[2]);
      mesh.scale.setScalar(r);
      mesh.userData = { siteId: site.id };
      groups.sites.add(mesh);
      siteMeshesRef.current.set(site.id, mesh);

      if (isUnhappy) {
        // Additive inner crimson aura shell
        const innerMat = new THREE.MeshBasicMaterial({
          color: 0xff1738,
          transparent: true,
          opacity: 0.32,
          blending: THREE.AdditiveBlending,
          depthWrite: false,
        });
        const innerHalo = new THREE.Mesh(haloSphere, innerMat);
        innerHalo.position.copy(mesh.position);
        const innerBaseScale = r * 1.38;
        innerHalo.scale.setScalar(innerBaseScale);
        groups.sites.add(innerHalo);

        // Soft radial bloom sprite for vivid glowing red halo
        const spriteMat = new THREE.SpriteMaterial({
          map: glowTextureRef.current!,
          color: 0xff1e3c,
          transparent: true,
          opacity: 0.85,
          blending: THREE.AdditiveBlending,
          depthWrite: false,
        });
        const glowSprite = new THREE.Sprite(spriteMat);
        glowSprite.position.copy(mesh.position);
        const spriteBaseScale = r * 4.2;
        glowSprite.scale.set(spriteBaseScale, spriteBaseScale, 1);
        groups.sites.add(glowSprite);

        unhappyGlowsRef.current.push({
          coreMat: mat,
          innerHalo,
          innerBaseScale,
          glowSprite,
          spriteBaseScale,
          phase: sIdx * 0.65,
        });
      } else if (site.classification === 'happy') {
        const haloMat = new THREE.MeshBasicMaterial({
          color: hex,
          transparent: true,
          opacity: 0.14,
          blending: THREE.AdditiveBlending,
          depthWrite: false,
        });
        const halo = new THREE.Mesh(haloSphere, haloMat);
        halo.position.copy(mesh.position);
        halo.scale.setScalar(r * 1.42);
        groups.sites.add(halo);
      }
    }

    // 4) GIST Grid Bounding Box
    const { origin, dims, spacing } = result.grid.meta;
    const bx = dims[0] * spacing;
    const by = dims[1] * spacing;
    const bz = dims[2] * spacing;
    const boxGeom = new THREE.BoxGeometry(bx, by, bz);
    const edges = new THREE.EdgesGeometry(boxGeom);
    const boxLine = new THREE.LineSegments(
      edges,
      new THREE.LineBasicMaterial({ color: 0x38bdf8, transparent: true, opacity: 0.25 })
    );
    boxLine.position.set(origin[0] + bx / 2, origin[1] + by / 2, origin[2] + bz / 2);
    groups.gridBox.add(boxLine);

    // Center camera smoothly on new system
    if (controlsRef.current && cameraRef.current) {
      controlsRef.current.target.copy(pocketCenter);
      cameraRef.current.position.set(
        pocketCenter.x + 14.5,
        pocketCenter.y + 9.5,
        pocketCenter.z + 17.5
      );
      controlsRef.current.update();
    }
  }, [result, pocketCenter]);

  // Update layer visibility toggles
  useEffect(() => {
    const g = groupsRef.current;
    if (!g) return;
    g.cartoon.visible = layers.proteinStyle === 'cartoon';
    g.tube.visible = layers.proteinStyle === 'tube';
    g.sidechains.visible = layers.sidechains;
    g.sites.visible = layers.sites;
    g.contacts.visible = layers.contacts;
    g.gridBox.visible = layers.gridBox;
    if (!layers.siteLabels) {
      setLabels([]);
    }
  }, [layers.proteinStyle, layers.sidechains, layers.sites, layers.siteLabels, layers.contacts, layers.gridBox]);

  // Rebuild Marching Tetrahedra volumetric isosurface when field/isovalue/wireframe changes
  useEffect(() => {
    const g = groupsRef.current;
    if (!g) return;
    clearGroup(g.isosurface);

    const selected = selectScalarField(result.grid, layers.isoField);
    if (!selected) return;

    const geom = buildIsosurfaceGeometry(result.grid, selected.values, layers.isoValue);
    if (geom.getAttribute('position').count === 0) {
      geom.dispose();
      return;
    }

    const mat = new THREE.MeshPhysicalMaterial({
      color: selected.color,
      emissive: selected.color,
      emissiveIntensity: 0.18,
      transparent: true,
      opacity: layers.isoWireframe ? 0.55 : 0.34,
      wireframe: layers.isoWireframe,
      roughness: 0.25,
      side: THREE.DoubleSide,
      depthWrite: false,
    });
    g.isosurface.add(new THREE.Mesh(geom, mat));
  }, [result.grid, layers.isoField, layers.isoValue, layers.isoWireframe]);

  // Smoothly focus 3D camera when focusRequest fires (clicked water or showcased ligand)
  useEffect(() => {
    if (!focusRequest || !cameraRef.current || !controlsRef.current) return;
    const tgt = new THREE.Vector3(...focusRequest.center);
    const curDir = cameraRef.current.position
      .clone()
      .sub(controlsRef.current.target)
      .normalize();
    if (curDir.lengthSq() < 0.01) curDir.set(0.6, 0.4, 0.7).normalize();
    const dist = focusRequest.distance ?? 10.5;
    camAnimRef.current = {
      targetEnd: tgt,
      posEnd: tgt.clone().add(curDir.multiplyScalar(dist)),
      active: true,
    };
  }, [focusRequest]);

  // Update selection ring + PandaMap color-coded typed 3D contact lines
  useEffect(() => {
    const g = groupsRef.current;
    if (!g) return;
    clearGroup(g.contacts);

    const site = result.sites.find((s) => s.id === selectedSiteId);
    if (site) {
      g.selectionRing.position.set(...site.center);
      g.selectionRing.visible = true;
    } else {
      g.selectionRing.visible = false;
    }

    // Prefer typed PandaMap interaction lines when an InteractionProfile is active
    if (interactionProfile && interactionProfile.interactions.length > 0) {
      for (const item of interactionProfile.interactions) {
        if (!item.protein_pos || !item.target_pos) continue;
        const p1 = new THREE.Vector3(...item.target_pos);
        const p2 = new THREE.Vector3(...item.protein_pos);
        const isHovered =
          hoveredInteraction &&
          hoveredInteraction.residue_number === item.residue_number &&
          hoveredInteraction.protein_atom === item.protein_atom &&
          hoveredInteraction.interaction_type === item.interaction_type;
        const color = new THREE.Color(interactionColorHex(item.interaction_type));

        if (isHovered) {
          // Bright glowing cylinder beam for the hovered PandaMap interaction
          const d = p1.distanceTo(p2);
          if (d > 0.05) {
            const cyl = new THREE.Mesh(
              new THREE.CylinderGeometry(0.09, 0.09, d, 10),
              new THREE.MeshBasicMaterial({ color, transparent: true, opacity: 0.95 })
            );
            cyl.position.copy(p1.clone().add(p2).multiplyScalar(0.5));
            cyl.quaternion.setFromUnitVectors(
              new THREE.Vector3(0, 1, 0),
              p2.clone().sub(p1).normalize()
            );
            g.contacts.add(cyl);
          }
        } else {
          const lineGeom = new THREE.BufferGeometry().setFromPoints([p1, p2]);
          const lineMat = new THREE.LineDashedMaterial({
            color,
            dashSize: 0.28,
            gapSize: 0.14,
            transparent: true,
            opacity: hoveredInteraction ? 0.35 : 0.88,
          });
          const line = new THREE.Line(lineGeom, lineMat);
          line.computeLineDistances();
          g.contacts.add(line);
        }
      }
      return;
    }

    if (!site) return;
    const sp = new THREE.Vector3(...site.center);
    for (const contact of site.nearby_residues) {
      const atom = result.solute_atoms.find(
        (a) =>
          a.chain_id === contact.chain_id &&
          a.res_seq === contact.res_seq &&
          a.name === contact.atom_name
      );
      if (!atom) continue;
      const ap = new THREE.Vector3(...atom.pos);
      const lineGeom = new THREE.BufferGeometry().setFromPoints([sp, ap]);
      const lineMat = new THREE.LineDashedMaterial({
        color: contact.is_polar ? 0x22d3ee : 0xf59e0b,
        dashSize: 0.28,
        gapSize: 0.16,
        transparent: true,
        opacity: 0.85,
      });
      const line = new THREE.Line(lineGeom, lineMat);
      line.computeLineDistances();
      g.contacts.add(line);
    }
  }, [selectedSiteId, result, interactionProfile, hoveredInteraction]);

  // Render active sample ligand OR interactive 3D medicinal-chemistry displacement probe
  useEffect(() => {
    const g = groupsRef.current;
    if (!g) return;
    clearGroup(g.ligand);

    if (probe.mode === 'custom') {
      const geom = new THREE.SphereGeometry(probe.radius, 28, 28);
      const mat = new THREE.MeshPhysicalMaterial({
        color: 0xa855f7,
        emissive: 0x9333ea,
        emissiveIntensity: 0.25,
        transparent: true,
        opacity: 0.36,
        roughness: 0.2,
        depthWrite: false,
      });
      const sphere = new THREE.Mesh(geom, mat);
      sphere.position.set(...probe.center);
      g.ligand.add(sphere);

      const wire = new THREE.Mesh(
        new THREE.SphereGeometry(probe.radius, 14, 14),
        new THREE.MeshBasicMaterial({
          color: 0xd8b4fe,
          wireframe: true,
          transparent: true,
          opacity: 0.35,
        })
      );
      wire.position.set(...probe.center);
      g.ligand.add(wire);
      return;
    }

    if (!activeLigand) return;

    const up = new THREE.Vector3(0, 1, 0);
    const atomGeom = new THREE.SphereGeometry(0.32, 16, 16);
    const bondGeom = new THREE.CylinderGeometry(0.12, 0.12, 1, 10);

    for (let i = 0; i < activeLigand.atoms.length; i++) {
      const a = activeLigand.atoms[i];
      const col = a.element === 'C' ? 0xc084fc : (ELEMENT_COLORS[a.element] ?? 0xc084fc);
      const mat = new THREE.MeshPhysicalMaterial({
        color: col,
        emissive: col,
        emissiveIntensity: 0.2,
        roughness: 0.25,
        metalness: 0.1,
      });
      const m = new THREE.Mesh(atomGeom, mat);
      m.position.set(...a.pos);
      g.ligand.add(m);

      for (let j = i + 1; j < activeLigand.atoms.length; j++) {
        const b = activeLigand.atoms[j];
        const pa = new THREE.Vector3(...a.pos);
        const pb = new THREE.Vector3(...b.pos);
        const d = pa.distanceTo(pb);
        if (d > 0.7 && d < 1.95) {
          const mid = pa.clone().add(pb).multiplyScalar(0.5);
          const dir = pb.clone().sub(pa).normalize();
          const cyl = new THREE.Mesh(
            bondGeom,
            new THREE.MeshStandardMaterial({ color: 0xa855f7, roughness: 0.35 })
          );
          cyl.position.copy(mid);
          cyl.scale.set(1, d, 1);
          cyl.quaternion.setFromUnitVectors(up, dir);
          g.ligand.add(cyl);
        }
      }
    }
  }, [probe, activeLigand]);

  // Render 3D Glowing Growth-Vector Arrows & Selectivity Diff Hotspots
  useEffect(() => {
    const g = groupsRef.current;
    if (!g) return;
    clearGroup(g.designOverlay);

    const up = new THREE.Vector3(0, 1, 0);

    // 1) Golden-amber 3D arrows from ligand exit atoms into unhappy waters
    for (const v of growthVectors) {
      const start = new THREE.Vector3(...v.exit_pos);
      const end = new THREE.Vector3(...v.site_center);
      const dir = end.clone().sub(start);
      const totalLen = dir.length();
      if (totalLen < 0.8) continue;
      const unit = dir.clone().normalize();
      const isSelected = selectedVectorRank === v.rank;
      const col = v.happy_water_warning ? 0xfb7185 : isSelected ? 0xfef08a : 0xfbbf24;

      const headLen = Math.min(0.85, totalLen * 0.35);
      const shaftLen = Math.max(0.2, totalLen - headLen - 0.55);
      const shaftStart = start.clone().addScaledVector(unit, 0.25);
      const shaftMid = shaftStart.clone().addScaledVector(unit, shaftLen * 0.5);
      const headPos = shaftStart.clone().addScaledVector(unit, shaftLen + headLen * 0.45);

      const mat = new THREE.MeshStandardMaterial({
        color: col,
        emissive: col,
        emissiveIntensity: isSelected ? 0.75 : 0.45,
        roughness: 0.25,
        metalness: 0.15,
      });

      const shaft = new THREE.Mesh(
        new THREE.CylinderGeometry(isSelected ? 0.11 : 0.075, isSelected ? 0.11 : 0.075, shaftLen, 10),
        mat
      );
      shaft.position.copy(shaftMid);
      shaft.quaternion.setFromUnitVectors(up, unit);
      g.designOverlay.add(shaft);

      const cone = new THREE.Mesh(
        new THREE.ConeGeometry(isSelected ? 0.28 : 0.21, headLen, 14),
        mat
      );
      cone.position.copy(headPos);
      cone.quaternion.setFromUnitVectors(up, unit);
      g.designOverlay.add(cone);
    }

    // 2) Selectivity Diff 3D Rings/Halos (Magenta = Target-Selective, Cyan = Off-Target Liability)
    if (selectivityReport) {
      for (const d of selectivityReport.diffs) {
        if (d.status !== 'target_selective' && d.status !== 'offtarget_liability') continue;
        const col = d.status === 'target_selective' ? 0xe879f9 : 0x22d3ee;
        const shell = new THREE.Mesh(
          new THREE.SphereGeometry(1.38, 22, 22),
          new THREE.MeshBasicMaterial({
            color: col,
            wireframe: true,
            transparent: true,
            opacity: 0.55,
          })
        );
        shell.position.set(...d.center);
        g.designOverlay.add(shell);
      }
    }
  }, [growthVectors, selectedVectorRank, selectivityReport]);

  const setCameraPreset = (preset: 'pocket' | 'top' | 'side' | 'focus') => {
    const cam = cameraRef.current;
    const ctrl = controlsRef.current;
    if (!cam || !ctrl) return;
    const selected = result.sites.find((s) => s.id === selectedSiteId);
    const tgt =
      preset === 'focus' && selected
        ? new THREE.Vector3(...selected.center)
        : pocketCenter.clone();
    ctrl.target.copy(tgt);
    if (preset === 'pocket') {
      cam.position.set(tgt.x + 14.5, tgt.y + 9.5, tgt.z + 17.5);
    } else if (preset === 'top') {
      cam.position.set(tgt.x, tgt.y + 24, tgt.z + 0.01);
    } else if (preset === 'side') {
      cam.position.set(tgt.x + 24, tgt.y + 2, tgt.z);
    } else if (preset === 'focus') {
      cam.position.set(tgt.x + 7.5, tgt.y + 4.5, tgt.z + 8.5);
    }
    ctrl.update();
  };

  return (
    <div className="relative h-full w-full overflow-hidden bg-[radial-gradient(ellipse_at_center,_#111c33_0%,_#070b14_75%)]">
      <div ref={containerRef} className="h-full w-full" />

      {/* Crisp 2D Projected Hydration Site Labels */}
      {layers.siteLabels && layers.sites && (
        <div className="pointer-events-none absolute inset-0 overflow-hidden">
          {labels.map(
            (l) =>
              l.visible && (
                <button
                  key={l.id}
                  onClick={() => {
                    onSelectSite(l.id);
                    onInspectWater(l.id);
                  }}
                  style={{
                    transform: `translate3d(${l.x}px, ${l.y - 18}px, 0) translate(-50%, -100%)`,
                    borderColor: l.selected ? '#22d3ee' : `${l.color}66`,
                  }}
                  className={`pointer-events-auto absolute left-0 top-0 flex items-center gap-1 rounded-full border px-1.5 py-0.5 text-[10px] font-semibold backdrop-blur-md transition-shadow ${
                    l.selected
                      ? 'bg-slate-900/95 text-cyan-200 shadow-[0_0_12px_rgba(34,211,238,0.45)]'
                      : 'bg-slate-950/75 text-slate-200 hover:bg-slate-900/95'
                  }`}
                >
                  <span
                    className="h-1.5 w-1.5 rounded-full"
                    style={{ backgroundColor: l.color }}
                  />
                  <span>{l.label}</span>
                  <span className="font-mono-num text-[9px] text-slate-300">
                    {l.dg >= 0 ? `+${l.dg.toFixed(1)}` : l.dg.toFixed(1)}
                  </span>
                </button>
              )
          )}
        </div>
      )}

      {/* Top-left Auto-Ligand Showcase Bar */}
      <div className="absolute left-3 top-3 z-20 flex flex-wrap items-center gap-1.5 rounded-xl border border-purple-500/30 bg-slate-950/85 p-1.5 shadow-lg backdrop-blur-md">
        <span className="flex items-center gap-1 px-1.5 text-[10px] font-bold uppercase tracking-wider text-purple-300">
          <Hexagon className="h-3.5 w-3.5" />
          Ligands
        </span>

        {result.sample_ligands.map((lig, idx) => {
          const isActive = probe.mode === 'ligand' && probe.ligandIndex === idx;
          const shortName = lig.name.split(' (')[0];
          return (
            <div key={`${lig.name}-${idx}`} className="flex items-center">
              <button
                onClick={() => (isActive ? onHideLigand() : onShowcaseLigand(idx))}
                title={lig.description || `Showcase ${lig.name} in 3D`}
                className={`rounded-l-lg border px-2 py-1 text-[11px] font-semibold transition ${
                  isActive
                    ? 'border-purple-400/70 bg-purple-500/25 text-purple-100'
                    : 'border-slate-700/80 bg-slate-900/80 text-slate-300 hover:border-purple-500/40 hover:text-white'
                }`}
              >
                {shortName}
              </button>
              <button
                onClick={() => onInspectLigand(idx)}
                title={`Open PandaMap interaction viewpoint for ${lig.name}`}
                className={`rounded-r-lg border border-l-0 px-1.5 py-1 text-[10px] transition ${
                  isActive
                    ? 'border-purple-400/70 bg-purple-500/35 text-cyan-200 hover:bg-purple-500/50'
                    : 'border-slate-700/80 bg-slate-900/60 text-cyan-300 hover:bg-slate-800'
                }`}
              >
                <Sparkles className="h-3 w-3" />
              </button>
            </div>
          );
        })}

        <input
          ref={ligandUploadRef}
          type="file"
          accept=".pdb,.sdf,.mol"
          className="hidden"
          onChange={(e) => {
            const f = e.target.files?.[0];
            if (f) onUploadLigand(f);
            e.target.value = '';
          }}
        />
        <button
          onClick={() => ligandUploadRef.current?.click()}
          title="Upload a docked ligand (.pdb, .sdf, .mol) to showcase & run PandaMap interactions"
          className="flex items-center gap-1 rounded-lg border border-dashed border-purple-500/40 bg-purple-500/10 px-2 py-1 text-[11px] font-medium text-purple-200 transition hover:bg-purple-500/20"
        >
          <Plus className="h-3 w-3" />
          Add Ligand
        </button>
      </div>

      {/* Top-right Camera Presets */}
      <div className="absolute right-3 top-3 flex items-center gap-1 rounded-lg border border-slate-800/80 bg-slate-950/80 p-1 backdrop-blur-md">
        <button
          onClick={() => setCameraPreset('pocket')}
          title="Reset Pocket View"
          className="flex items-center gap-1 rounded-md px-2 py-1 text-[11px] font-medium text-slate-300 hover:bg-slate-800 hover:text-white"
        >
          <RotateCcw className="h-3.5 w-3.5" />
          Reset
        </button>
        <button
          onClick={() => setCameraPreset('top')}
          className="rounded-md px-2 py-1 text-[11px] font-medium text-slate-300 hover:bg-slate-800 hover:text-white"
        >
          Top
        </button>
        <button
          onClick={() => setCameraPreset('side')}
          className="rounded-md px-2 py-1 text-[11px] font-medium text-slate-300 hover:bg-slate-800 hover:text-white"
        >
          Side
        </button>
        {selectedSiteId !== null && (
          <button
            onClick={() => setCameraPreset('focus')}
            className="flex items-center gap-1 rounded-md bg-cyan-500/15 px-2 py-1 text-[11px] font-medium text-cyan-300 hover:bg-cyan-500/25"
          >
            <Maximize2 className="h-3 w-3" />
            Focus
          </button>
        )}
      </div>

      {/* Hover Tooltip */}
      {hoveredSite && !interactionProfile && (
        <div className="pointer-events-none absolute left-3 top-16 max-w-xs rounded-xl border border-slate-700/80 bg-slate-950/90 px-3 py-2 shadow-xl backdrop-blur-md">
          <div className="flex items-center gap-2">
            <span
              className="h-2.5 w-2.5 rounded-full"
              style={{ backgroundColor: siteColorHex(hoveredSite.classification) }}
            />
            <span className="text-xs font-bold text-white">{hoveredSite.label}</span>
            <span className="font-mono-num text-xs font-semibold text-slate-200">
              ΔG = {hoveredSite.delta_g >= 0 ? '+' : ''}
              {hoveredSite.delta_g.toFixed(2)} kcal/mol
            </span>
          </div>
          <div className="mt-1 flex gap-3 font-mono-num text-[11px] text-slate-400">
            <span>ΔH {hoveredSite.delta_h >= 0 ? '+' : ''}{hoveredSite.delta_h.toFixed(1)}</span>
            <span>-TΔS +{hoveredSite.neg_tds_total.toFixed(1)}</span>
            <span>Occ {(hoveredSite.occupancy * 100).toFixed(0)}%</span>
          </div>
        </div>
      )}

      {/* Bottom-left Thermodynamic Legend */}
      <div className="pointer-events-none absolute bottom-3 left-3 flex flex-wrap items-center gap-3 rounded-lg border border-slate-800/80 bg-slate-950/80 px-3 py-1.5 text-[11px] text-slate-300 backdrop-blur-md">
        <span className="flex items-center gap-1.5">
          <span className="h-2.5 w-2.5 rounded-full bg-rose-500 shadow-[0_0_8px_#f43f5e]" />
          Unhappy (Displace)
        </span>
        <span className="flex items-center gap-1.5">
          <span className="h-2.5 w-2.5 rounded-full bg-amber-500" />
          Marginal
        </span>
        <span className="flex items-center gap-1.5">
          <span className="h-2.5 w-2.5 rounded-full bg-emerald-500 shadow-[0_0_8px_#10b981]" />
          Happy (Keep/Bridge)
        </span>
        <span className="hidden items-center gap-1 text-slate-500 sm:flex">
          <Compass className="h-3 w-3" /> Drag to orbit · Scroll to zoom · Click water to inspect
        </span>
      </div>

      {/* Bottom-right Active Volumetric Indicator */}
      {layers.isoField !== 'none' && (
        <div className="pointer-events-none absolute bottom-3 right-3 flex items-center gap-1.5 rounded-lg border border-cyan-500/30 bg-slate-950/85 px-2.5 py-1 text-[11px] text-cyan-200 backdrop-blur-md">
          <Eye className="h-3.5 w-3.5 text-cyan-400" />
          <span>
            Isosurface: <strong>{layers.isoField}</strong> @{' '}
            <span className="font-mono-num">{layers.isoValue.toFixed(2)}</span>
          </span>
        </div>
      )}
    </div>
  );
};

function createRedGlowTexture(): THREE.CanvasTexture {
  const size = 128;
  const canvas = document.createElement('canvas');
  canvas.width = size;
  canvas.height = size;
  const ctx = canvas.getContext('2d')!;
  const half = size / 2;
  const grad = ctx.createRadialGradient(half, half, 0, half, half, half);
  grad.addColorStop(0.0, 'rgba(255, 110, 120, 1.0)');
  grad.addColorStop(0.24, 'rgba(255, 28, 56, 0.88)');
  grad.addColorStop(0.55, 'rgba(225, 10, 40, 0.36)');
  grad.addColorStop(1.0, 'rgba(180, 0, 20, 0.0)');
  ctx.fillStyle = grad;
  ctx.fillRect(0, 0, size, size);
  const tex = new THREE.CanvasTexture(canvas);
  tex.needsUpdate = true;
  return tex;
}

function clearGroup(group: THREE.Group) {
  while (group.children.length > 0) {
    const child = group.children[0];
    group.remove(child);
    if (
      child instanceof THREE.Mesh ||
      child instanceof THREE.Line ||
      child instanceof THREE.LineSegments
    ) {
      child.geometry.dispose();
      if (Array.isArray(child.material)) {
        child.material.forEach((m) => m.dispose());
      } else {
        child.material.dispose();
      }
    } else if (child instanceof THREE.Sprite) {
      child.material.dispose();
    }
  }
}
