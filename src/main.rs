use macroquad::prelude::*;

// --- NOUVELLES DIMENSIONS ---
const WIDTH: i32 = 1200;
const HEIGHT: i32 = 800;
const SIZE: usize = 100;         // Plus de cellules pour plus de détails
const SCALE: f32 = 12.0;         // Chaque cellule fera 12x12 pixels
const ITER: usize = 10;          // Précision des calculs
#[derive(PartialEq)]
enum GameState {
    Menu,
    Playing,
    GameOver,
}

// Cette fonction configure la fenêtre au démarrage
fn window_conf() -> Conf {
    Conf {
        window_title: "Simulation de Fluides Géante".to_owned(),
        window_width: WIDTH,
        window_height: HEIGHT,
        fullscreen: false,
        ..Default::default()
    }
}

struct Fluid {
    size: usize,
    dt: f32,
    diff: f32,
    visc: f32,
    s: Vec<f32>, 
    densities: Vec<Vec<f32>>, // Plusieurs couches de densité
    current_type: usize,      // Index du fluide actuel (0, 1 ou 2)
    vx: Vec<f32>,
    vy: Vec<f32>,
    vx0: Vec<f32>,
    vy0: Vec<f32>,
}

impl Fluid {
    fn new(size: usize, diffusion: f32, viscosity: f32, dt: f32) -> Self {
    let num_cells = size * size;
    Self {
        size,
        dt,
        diff: diffusion,
        visc: viscosity,
        s: vec![0.0; num_cells],
        // On initialise 3 fluides vides
        densities: vec![vec![0.0; num_cells], vec![0.0; num_cells], vec![0.0; num_cells]],
        current_type: 0,
        vx: vec![0.0; num_cells],
        vy: vec![0.0; num_cells],
        vx0: vec![0.0; num_cells],
        vy0: vec![0.0; num_cells],
    }
}

fn step(&mut self) {
    let size = self.size;
    
    // 1. On calcule la physique du mouvement (commune à tous)
    diffuse(1, &mut self.vx0, &self.vx, self.visc, self.dt, size);
    diffuse(2, &mut self.vy0, &self.vy, self.visc, self.dt, size);
    project(&mut self.vx0, &mut self.vy0, &mut self.vx, &mut self.vy, size);
    advect(1, &mut self.vx, &self.vx0, &self.vx0, &self.vy0, self.dt, size);
    advect(2, &mut self.vy, &self.vy0, &self.vx0, &self.vy0, self.dt, size);
    project(&mut self.vx, &mut self.vy, &mut self.vx0, &mut self.vy0, size);

    // 2. On diffuse et on déplace CHAQUE fluide
    for d_field in self.densities.iter_mut() {
        // On utilise self.s comme tampon temporaire
        diffuse(0, &mut self.s, d_field, self.diff, self.dt, size);
        advect(0, d_field, &self.s, &self.vx, &self.vy, self.dt, size);
    }
}

    fn add_density(&mut self, x: usize, y: usize, amount: f32) {
        let idx = x + y * self.size;
        // On ajoute uniquement au fluide sélectionné
        self.densities[self.current_type][idx] += amount;
    }

    fn add_velocity(&mut self, x: usize, y: usize, px: f32, py: f32) {
        let idx = x + y * self.size;
        self.vx[idx] += px;
        self.vy[idx] += py;
    }
}

// --- FONCTIONS MATHÉMATIQUES DU SOLVEUR ---

fn diffuse(b: i32, x: &mut [f32], x0: &[f32], diff: f32, dt: f32, size: usize) {
    let a = dt * diff * (size - 2) as f32 * (size - 2) as f32;
    lin_solve(b, x, x0, a, 1.0 + 4.0 * a, size);
}

fn lin_solve(b: i32, x: &mut [f32], x0: &[f32], a: f32, c: f32, size: usize) {
    for _ in 0..ITER {
        for j in 1..size - 1 {
            for i in 1..size - 1 {
                let idx = i + j * size;
                x[idx] = (x0[idx] + a * (x[idx-1] + x[idx+1] + x[idx-size] + x[idx+size])) / c;
            }
        }
        set_bnd(b, x, size);
    }
}

fn project(vx: &mut [f32], vy: &mut [f32], p: &mut [f32], div: &mut [f32], size: usize) {
    for j in 1..size - 1 {
        for i in 1..size - 1 {
            div[i + j * size] = -0.5 * (vx[i+1 + j*size] - vx[i-1 + j*size] + vy[i + (j+1)*size] - vy[i + (j-1)*size]) / size as f32;
            p[i + j * size] = 0.0;
        }
    }
    set_bnd(0, div, size);
    set_bnd(0, p, size);
    lin_solve(0, p, div, 1.0, 4.0, size);

    for j in 1..size - 1 {
        for i in 1..size - 1 {
            vx[i + j * size] -= 0.5 * (p[i+1 + j*size] - p[i-1 + j*size]) * size as f32;
            vy[i + j * size] -= 0.5 * (p[i + (j+1)*size] - p[i + (j-1)*size]) * size as f32;
        }
    }
    set_bnd(1, vx, size);
    set_bnd(2, vy, size);
}

fn advect(b: i32, d: &mut [f32], d0: &[f32], vx: &[f32], vy: &[f32], dt: f32, size: usize) {
    let dtx = dt * (size - 2) as f32;
    let dty = dt * (size - 2) as f32;

    for j in 1..size - 1 {
        for i in 1..size - 1 {
            let mut x = i as f32 - dtx * vx[i + j * size];
            let mut y = j as f32 - dty * vy[i + j * size];

            x = x.clamp(0.5, size as f32 - 1.5);
            y = y.clamp(0.5, size as f32 - 1.5);

            let i0 = x as usize; let i1 = i0 + 1;
            let j0 = y as usize; let j1 = j0 + 1;

            let s1 = x - i0 as f32; let s0 = 1.0 - s1;
            let t1 = y - j0 as f32; let t0 = 1.0 - t1;

            d[i + j * size] = s0 * (t0 * d0[i0 + j0 * size] + t1 * d0[i0 + j1 * size])
                            + s1 * (t0 * d0[i1 + j0 * size] + t1 * d0[i1 + j1 * size]);
        }
    }
    set_bnd(b, d, size);
}

fn set_bnd(b: i32, x: &mut [f32], size: usize) {
    for i in 1..size - 1 {
        x[i] = if b == 2 { -x[i + size] } else { x[i + size] };
        x[i + (size - 1) * size] = if b == 2 { -x[i + (size - 2) * size] } else { x[i + (size - 2) * size] };
    }
    for j in 1..size - 1 {
        x[j * size] = if b == 1 { -x[1 + j * size] } else { x[1 + j * size] };
        x[(size - 1) + j * size] = if b == 1 { -x[(size - 2) + j * size] } else { x[(size - 2) + j * size] };
    }
}

const GRAVITY: f32 = 0.4;
const JUMP_FORCE: f32 = -10.0; // Puissance du saut (négatif car vers le haut)

struct Player {
    x: f32,
    y: f32,
    vx_fluid: f32, // Vitesse pour le fluide
    vy_fluid: f32, 
    vel_y: f32,    // Vitesse physique du personnage (chute/saut)
    speed: f32,
    size: f32,
    jumps_left: u8,
}

impl Player {
    fn new(x: f32, y: f32) -> Self {
        Self { 
            x, y, 
            vx_fluid: 0.0, vy_fluid: 0.0, 
            vel_y: 0.0, 
            speed: 5.0, 
            size: 35.0,
            jumps_left: 2,
        }
    }

    fn update(&mut self, world: &World, current_fluid_type: usize) {
        // --- ADAPTATION DES STATS SELON LE FLUIDE ---
        // 0: Bleu (Rapide, Petit saut)
        // 1: Rouge (Moyen, Moyen saut)
        // 2: Vert (Lent, Haut saut)
        let (current_speed, current_jump) = match current_fluid_type {
            0 => (12.5, -7.0),   // Très rapide, petit bond
            1 => (8.8, -10.5),  // Équilibré (valeurs de base)
            2 => (5.5, -15.0),  // Lent, saut de géant
            _ => (8.8, -10.5),
        };

        let mut dx = 0.0;
        if is_key_down(KeyCode::Left)  { dx -= current_speed; }
        if is_key_down(KeyCode::Right) { dx += current_speed; }

        self.vel_y += GRAVITY;

        // Déplacement X
        self.x += dx;
        
        // Déplacement Y et collisions
        self.y += self.vel_y;
        
        let mut on_ground = false;
        let player_rect = Rect::new(self.x, self.y, self.size, self.size);

        for plat in &world.platforms {
            if player_rect.overlaps(&plat.rect) {
                if self.vel_y > 0.0 && self.y < plat.rect.y {
                    self.y = plat.rect.y - self.size;
                    self.vel_y = 0.0;
                    on_ground = true;
                    self.jumps_left = 2;
                }
            }
        }
        // --- LOGIQUE DU DOUBLE SAUT ---
        if (is_key_pressed(KeyCode::Space) || is_key_pressed(KeyCode::Up)) && self.jumps_left > 0 {
            self.vel_y = current_jump;
            self.jumps_left -= 1; // On consomme un saut

            // Petit bonus : Si c'est le DEUXIÈME saut (en l'air), on crée une onde de choc
            if self.jumps_left == 0 {
                self.vy_fluid = current_jump * 2.0; // Influence plus forte sur le fluide
            }
        }

        // Limite de chute
        if self.y > HEIGHT as f32 {
            self.y = 0.0;
            self.x = world.camera_x + 100.0;
            self.jumps_left = 2;
        }

        // On garde les vitesses pour le sillage du fluide
        self.vx_fluid = dx;
        self.vy_fluid = self.vel_y;
    }

    fn interact_with_fluid(&self, fluid: &mut Fluid) {
    let grid_x = (self.x / SCALE) as usize;
    let grid_y = (self.y / SCALE) as usize;

    if grid_x > 0 && grid_x < SIZE - 1 && grid_y > 0 && grid_y < SIZE - 1 {
        // --- INVERSION ICI ---
        // On multiplie par -2.0 au lieu de 1.5 pour que l'effet de sillage soit bien marqué
        let force_horizontale = -self.vx_fluid * 2.5; 
        
        // Pour la verticale, on peut aussi l'inverser : 
        // Quand on saute (vitesse vers le haut), on pousse le fluide vers le bas.
        let force_verticale = -self.vy_fluid * 1.5;

        fluid.add_velocity(grid_x, grid_y, force_horizontale, force_verticale);
        
        // On augmente un peu la densité émise pour que la traînée soit plus dense
        if self.vx_fluid.abs() > 0.1 || self.vy_fluid.abs() > 0.1 {
            fluid.add_density(grid_x, grid_y, 60.0);
        }
    }
}
}

struct Platform {
    rect: Rect,
    color: Color,
}

struct World {
    platforms: Vec<Platform>,
    enemies: Vec<Enemy>,
    next_spawn_x: f32,
    camera_x: f32,
    goal_x: f32,         // Position de la ligne d'arrivée
    current_level: u32,
}

impl World {
    fn new(level: u32) -> Self {
        let goal_dist = 3000.0 + (level as f32 * 1000.0); // Les niveaux sont de plus en plus longs
        let mut w = Self {
            platforms: Vec::new(),
            enemies: Vec::new(),
            next_spawn_x: 0.0,
            camera_x: 0.0,
            goal_x: goal_dist,
            current_level: level,
        };
        
        // Plateforme de départ
        w.platforms.push(Platform {
            rect: Rect::new(0.0, HEIGHT as f32 - 40.0, 400.0, 40.0),
            color: GRAY,
        });
        w.next_spawn_x = 500.0;
        w
    }

    fn update(&mut self, player_x: f32) {

        while self.next_spawn_x < player_x + WIDTH as f32 && self.next_spawn_x < self.goal_x {
        let width = rand::gen_range(150.0, 350.0);
        let rect = Rect::new(self.next_spawn_x, rand::gen_range(HEIGHT as f32 * 0.4, HEIGHT as f32 - 100.0), width, 20.0);
        
        self.platforms.push(Platform { rect, color: GRAY });

        // 30% de chance de générer un ennemi sur cette plateforme
        if rand::gen_range(0.0, 1.0) < 0.3 {
            self.enemies.push(Enemy::new(rect));
        }

        self.next_spawn_x += width + rand::gen_range(100.0, 300.0);
    }
}
}
struct Enemy {
    x: f32,
    y: f32,
    vx: f32,
    size: f32,
    platform_rect: Rect, // La plateforme sur laquelle il patrouille
    alive: bool,
}

impl Enemy {
    fn new(plat: Rect) -> Self {
        Self {
            x: plat.x + plat.w / 2.0,
            y: plat.y - 30.0,
            vx: rand::gen_range(2.0, 4.0),
            size: 30.0,
            platform_rect: plat,
            alive: true,
        }
    }

    fn update(&mut self, fluid: &mut Fluid, camera_x: f32) {
        if !self.alive { return; }

        self.x += self.vx;

        // Patrouille : si l'ennemi atteint le bord de sa plateforme, il fait demi-tour
        if self.x < self.platform_rect.x || self.x + self.size > self.platform_rect.x + self.platform_rect.w {
            self.vx *= -1.0;
            self.x = self.x.clamp(self.platform_rect.x, self.platform_rect.x + self.platform_rect.w - self.size);
        }

        // Interaction avec le fluide (traînée rouge)
        let screen_x = self.x - camera_x;
        let grid_x = (screen_x / SCALE) as usize;
        let grid_y = (self.y / SCALE) as usize;

        if grid_x > 0 && grid_x < SIZE - 1 && grid_y > 0 && grid_y < SIZE - 1 {
            fluid.add_velocity(grid_x, grid_y, self.vx * 0.5, 0.0);
            // On ajoute de la densité rouge (index 1 dans notre tableau de couleurs)
            let old_type = fluid.current_type;
            fluid.current_type = 1; 
            fluid.add_density(grid_x, grid_y, 15.0);
            fluid.current_type = old_type;
        }
    }

    fn draw(&self, camera_x: f32) {
        if !self.alive { return; }
        let sx = self.x - camera_x;
        // Un petit monstre épineux
        draw_poly(sx + self.size/2.0, self.y + self.size/2.0, 8, self.size/2.0, 0.0, RED);
        draw_circle(sx + self.size/2.0, self.y + self.size/2.0, self.size/4.0, BLACK); // Oeil
    }
}
struct Missile {
    x: f32,      // Position Monde
    y: f32,
    vx: f32,     // Vitesse
    color: Color,
    life: f32,   // Temps avant disparition
}

impl Missile {
    fn new(x: f32, y: f32, direction: f32) -> Self {
        // Génération d'une couleur aléatoire
        let color = Color::new(
            rand::gen_range(0.5, 1.0),
            rand::gen_range(0.5, 1.0),
            rand::gen_range(0.5, 1.0),
            1.0,
        );
        
        Self {
            x,
            y,
            vx: direction * 35.0, // Vitesse du missile
            color,
            life: 2.0, // Dure 2 secondes
        }
    }

    fn update(&mut self, dt: f32, fluid: &mut Fluid, camera_x: f32) -> bool {
        self.x += self.vx;
        self.life -= dt;

        // Interaction avec le fluide
        let screen_x = self.x - camera_x;
        let grid_x = (screen_x / SCALE) as usize;
        let grid_y = (self.y / SCALE) as usize;

        if grid_x > 0 && grid_x < SIZE - 1 && grid_y > 0 && grid_y < SIZE - 1 {
            // Le missile laisse une traînée de fluide
            // On ajoute de la vélocité dans le sens du missile
            fluid.add_velocity(grid_x, grid_y, self.vx * 0.5, 0.0);
            
            // On ajoute de la densité (on utilise le fluide actuel du joueur pour simplifier)
            fluid.add_density(grid_x, grid_y, 40.0);
        }

        self.life > 0.0 && screen_x > 0.0 && screen_x < WIDTH as f32
    }

    fn draw(&self, camera_x: f32) {
        // On dessine une petite traînée lumineuse
        draw_line(
            self.x - camera_x, self.y,
            self.x - camera_x - (self.vx * 2.0), self.y,
            4.0, self.color
        );
        // La tête du missile
        draw_circle(self.x - camera_x, self.y, 4.0, WHITE);
    }
}

fn render_fluid(fluid: &Fluid, colors: &[Color; 3]) {
    // Supprime la définition locale de colors ici, on utilise celle passée en paramètre
    for j in 0..SIZE {
        for i in 0..SIZE {
            let idx = i + j * SIZE;
            let mut final_r = 0.0;
            let mut final_g = 0.0;
            let mut final_b = 0.0;

            for (f_idx, d_field) in fluid.densities.iter().enumerate() {
                let d = d_field[idx];
                if d > 0.5 {
                    let intensity = (d / 120.0).min(1.0);
                    final_r += colors[f_idx].r * intensity;
                    final_g += colors[f_idx].g * intensity;
                    final_b += colors[f_idx].b * intensity;
                }
            }

            if final_r > 0.02 || final_g > 0.02 || final_b > 0.02 {
                draw_rectangle(
                    i as f32 * SCALE, 
                    j as f32 * SCALE, 
                    SCALE, 
                    SCALE, 
                    Color::new(final_r.min(1.0), final_g.min(1.0), final_b.min(1.0), 0.6)
                );
            }
        }
    }
}

fn draw_stick_man(x: f32, y: f32, size: f32, color: Color, is_moving: bool) {
    let head_radius = size * 0.2;
    let torso_height = size * 0.4;
    let limb_length = size * 0.35;
    
    // Position de la tête (centrée horizontalement)
    let cx = x + size / 2.0;
    let head_y = y + head_radius;
    
    // 1. Tête
    draw_circle(cx, head_y, head_radius, color);
    draw_circle_lines(cx, head_y, head_radius, 2.0, WHITE); // Contour pour la visibilité

    // 2. Corps (Torse)
    let torso_bottom_y = head_y + head_radius + torso_height;
    draw_line(cx, head_y + head_radius, cx, torso_bottom_y, 2.0, color);

    // 3. Animation des membres (basée sur le temps)
    let mut wave = 0.0;
    if is_moving {
        wave = (get_time() * 15.0).sin() as f32; // Oscillation rapide pour la course
    }

    // 4. Bras
    let arm_y = head_y + head_radius + 5.0;
    let arm_spread = if is_moving { wave * 10.0 } else { 10.0 };
    // Bras gauche
    draw_line(cx, arm_y, cx - limb_length, arm_y + arm_spread, 2.0, color);
    // Bras droit
    draw_line(cx, arm_y, cx + limb_length, arm_y - arm_spread, 2.0, color);

    // 5. Jambes
    let leg_wave = if is_moving { wave * 15.0 } else { 0.0 };
    // Jambe gauche
    draw_line(cx, torso_bottom_y, cx - 5.0 + leg_wave, y + size, 2.0, color);
    // Jambe droite
    draw_line(cx, torso_bottom_y, cx + 5.0 - leg_wave, y + size, 2.0, color);
}

fn draw_goal(goal_x: f32, camera_x: f32) {
    let screen_x = goal_x - camera_x;
    // Un faisceau de lumière verte
    draw_rectangle(screen_x, 0.0, 50.0, HEIGHT as f32, Color::new(0.0, 1.0, 0.0, 0.3));
    draw_rectangle_lines(screen_x, 0.0, 50.0, HEIGHT as f32, 4.0, GREEN);
    draw_text("ARRIVÉE", screen_x - 20.0, 50.0, 30.0, GREEN);
}

// --- MAIN LOOP ---
#[macroquad::main(window_conf)]
async fn main() {
    // --- DÉCLARATION DES VARIABLES (Correction des erreurs) ---
    let mut state = GameState::Menu; 
    let mut current_level = 1;
    let mut lives: i32 = 5;               // Déclaré ici !
    let mut game_start_time = get_time(); // Déclaré ici !
    
    // Objets du jeu
    let mut fluid = Fluid::new(SIZE, 0.00001, 0.0000001, 0.04);
    let mut player = Player::new(100.0, HEIGHT as f32 - 100.0);
    let mut world = World::new(current_level);
    let mut missiles: Vec<Missile> = Vec::new();
    let mut last_shot_time = 0.0;
    
    let colors = [
        Color::new(0.0, 0.7, 1.0, 1.0), // Bleu
        Color::new(1.0, 0.1, 0.4, 1.0), // Rouge
        Color::new(0.4, 1.0, 0.2, 1.0), // Vert
    ];

    loop {
        // Un seul clear_background au début de la boucle suffit
        clear_background(BLACK);

        match state {
            // ==========================================
            // ÉTAT : MENU PRINCIPAL
            // ==========================================
            GameState::Menu => {
                let t = get_time() as f32;
                fluid.add_velocity(SIZE/2, SIZE/2, t.cos() * 5.0, t.sin() * 5.0);
                fluid.add_density(SIZE/2, SIZE/2, 20.0);
                fluid.step();
                render_fluid(&fluid, &colors);

                let title_y = 200.0 + (get_time() as f32).sin() * 10.0;
                draw_text("FLUID RUNNER", WIDTH as f32 / 2.0 - 240.0, title_y, 80.0, WHITE);

                let btn_rect = Rect::new(WIDTH as f32 / 2.0 - 120.0, 400.0, 240.0, 70.0);
                let (mx, my) = mouse_position();

                let mut btn_color = Color::new(0.3, 0.3, 0.3, 1.0);
                if btn_rect.contains(Vec2::new(mx, my)) {
                    btn_color = WHITE;
                    if is_mouse_button_pressed(MouseButton::Left) {
                        // INITIALISATION NOUVELLE PARTIE
                        lives = 5;
                        current_level = 1;
                        game_start_time = get_time();
                        world = World::new(current_level);
                        player = Player::new(100.0, HEIGHT as f32 - 100.0);
                        fluid.densities.iter_mut().for_each(|d| d.fill(0.0));
                        state = GameState::Playing;
                    }
                }

                draw_rectangle(btn_rect.x, btn_rect.y, btn_rect.w, btn_rect.h, btn_color);
                draw_text("COMMENCER", btn_rect.x + 30.0, btn_rect.y + 45.0, 35.0, BLACK);
            }

            // ==========================================
            // ÉTAT : EN JEU
            // ==========================================
            GameState::Playing => {
                let mut should_reset = false;

                // 1. Logique des ennemis et collisions
                for enemy in world.enemies.iter_mut() {
                    enemy.update(&mut fluid, world.camera_x);
                    let player_rect = Rect::new(player.x, player.y, player.size, player.size);
                    let enemy_rect = Rect::new(enemy.x, enemy.y, enemy.size, enemy.size);

                    if enemy.alive && player_rect.overlaps(&enemy_rect) {
                        should_reset = true;
                        break;
                    }

                    for m in missiles.iter_mut() {
                        if enemy.alive && Rect::new(m.x, m.y, 10.0, 10.0).overlaps(&enemy_rect) {
                            enemy.alive = false;
                            m.life = 0.0;
                            let gx = ((m.x - world.camera_x) / SCALE) as usize;
                            let gy = (m.y / SCALE) as usize;
                            if gx < SIZE && gy < SIZE { fluid.add_density(gx, gy, 800.0); }
                        }
                    }
                }

                // 2. Gestion de la mort / chute / reset
                if should_reset || player.y > HEIGHT as f32 {
                    lives -= 1;
                    if lives <= 0 {
                        state = GameState::GameOver;
                    } else {
                        // On recommence le niveau
                        world = World::new(current_level);
                        player = Player::new(100.0, HEIGHT as f32 - 100.0);
                        missiles.clear();
                        fluid.densities.iter_mut().for_each(|d| d.fill(0.0));
                    }
                }

                // 3. Logique de niveau (Arrivée)
                if player.x >= world.goal_x {
                    current_level += 1;
                    world = World::new(current_level);
                    player = Player::new(100.0, HEIGHT as f32 - 100.0);
                    fluid.densities.iter_mut().for_each(|d| d.fill(0.0));
                }

                // 4. Inputs & Caméra
                let (_, wheel_y) = mouse_wheel();
                if wheel_y > 0.0 { fluid.current_type = (fluid.current_type + 1) % 3; }
                else if wheel_y < 0.0 { fluid.current_type = (fluid.current_type + 2) % 3; }

                if is_key_pressed(KeyCode::Z) && get_time() - last_shot_time > 0.2 {
                    let dir = if player.vx_fluid < 0.0 { -1.0 } else { 1.0 };
                    missiles.push(Missile::new(player.x + player.size/2.0, player.y + player.size/3.0, dir));
                    last_shot_time = get_time();
                }

                player.update(&world, fluid.current_type);
                world.camera_x = player.x - WIDTH as f32 / 4.0;
                world.update(player.x);
                
                let dt = get_frame_time();
                missiles.retain_mut(|m| m.update(dt, &mut fluid, world.camera_x));

                // Interaction Fluide
                let screen_px = player.x - world.camera_x;
                let gx = (screen_px / SCALE) as usize;
                let gy = (player.y / SCALE) as usize;
                if gx < SIZE - 1 && gy < SIZE - 1 {
                    fluid.add_velocity(gx, gy, -player.vx_fluid * 2.0, -player.vy_fluid * 1.5);
                    fluid.add_density(gx, gy, 70.0);
                }
                fluid.step();

                // 5. Rendu
                render_fluid(&fluid, &colors);
                draw_goal(world.goal_x, world.camera_x);
                for enemy in &world.enemies { enemy.draw(world.camera_x); }
                for plat in &world.platforms {
                    draw_rectangle(plat.rect.x - world.camera_x, plat.rect.y, plat.rect.w, plat.rect.h, plat.color);
                    draw_rectangle_lines(plat.rect.x - world.camera_x, plat.rect.y, plat.rect.w, plat.rect.h, 2.0, WHITE);
                }
                for m in &missiles { m.draw(world.camera_x); }
                draw_stick_man(player.x - world.camera_x, player.y, player.size, colors[fluid.current_type], player.vx_fluid.abs() > 0.1);

                // UI
                let elapsed = get_time() - game_start_time;
                draw_text(&format!("VIES: {} | NIVEAU: {} | TEMPS: {:.1}s", lives, current_level, elapsed), 20.0, 30.0, 25.0, WHITE);
                let progress = (player.x / world.goal_x).min(1.0);
                draw_rectangle(20.0, 45.0, 200.0 * progress, 8.0, GREEN);
            }

            // ==========================================
            // ÉTAT : GAME OVER
            // ==========================================
            GameState::GameOver => {
                draw_text("GAME OVER", WIDTH as f32 / 2.0 - 180.0, 250.0, 70.0, RED);
                
                let btn_restart = Rect::new(WIDTH as f32 / 2.0 - 110.0, 350.0, 220.0, 50.0);
                let btn_menu = Rect::new(WIDTH as f32 / 2.0 - 110.0, 420.0, 220.0, 50.0);
                let (mx, my) = mouse_position();

                // Bouton RECOMMENCER
                if btn_restart.contains(Vec2::new(mx, my)) && is_mouse_button_pressed(MouseButton::Left) {
                    lives = 5;
                    current_level = 1;
                    game_start_time = get_time();
                    world = World::new(current_level);
                    player = Player::new(100.0, HEIGHT as f32 - 100.0);
                    fluid.densities.iter_mut().for_each(|d| d.fill(0.0));
                    state = GameState::Playing;
                }

                // Bouton MENU
                if btn_menu.contains(Vec2::new(mx, my)) && is_mouse_button_pressed(MouseButton::Left) {
                    state = GameState::Menu;
                }

                draw_rectangle(btn_restart.x, btn_restart.y, btn_restart.w, btn_restart.h, GRAY);
                draw_text("RECOMMENCER", btn_restart.x + 20.0, btn_restart.y + 35.0, 30.0, BLACK);
                draw_rectangle(btn_menu.x, btn_menu.y, btn_menu.w, btn_menu.h, GRAY);
                draw_text("ECRAN TITRE", btn_menu.x + 35.0, btn_menu.y + 35.0, 30.0, BLACK);
            }
        }
        next_frame().await
    }
}