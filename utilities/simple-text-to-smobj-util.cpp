// compile with g++ -std=c++17 -Wall -Werror -g -DGLM_ENABLE_EXPERIMENTAL -O2 -o simple-text-to-smobj-util simple-text-to-smobj-util.cpp sm.o    

#include "sm.hpp"

#include <string>
#include <iostream>
#include <unordered_map>
#include <vector>
#include <fstream>
#include <sstream>
#include <list>
#include <iterator>
#include <bitset>



// as most crocheters are right handed and they crochet to the left, 
// i will designate left as 0. sorry, left handers
enum Direction{
	left = 0, 
	right = 1,
};

//likewise, the front is the natural state.
//need a better name.... could just make it a bool
enum Flipped{
	front = 0,
	back = 1,
};

//AD added new face with direction struct
struct FaceWithDirection{
	sm::Library::Face face;
	Direction direction;
	Flipped flip; 
};

// --------- a potential fix for a safe way to get the edge. 
// struct EdgeResultForSquareFaces {
// 	sm::Library::Face::Edge bottom_edge;
// 	sm::Library::Face::Edge right_edge;
// 	sm::Library::Face::Edge top_edge;
// 	sm::Library::Face::Edge left_edge;

// 	uint32_t bottom_edge_index;
// 	uint32_t right_edge_index; 
// 	uint32_t top_edge_index;
// 	uint32_t left_edge_index;	
// };

// EdgeResultForSquareFaces get_face_edges_for_square_faces(sm::Library::Face f){
// 	EdgeResultForSquareFaces result;
// 	for (int i = 0; i < f.edges.size(); i++){
// 		sm::Library::Face::Edge::Direction v = f.edges.at(i).direction;
// 		std::string type = f.edges.at(i).type;


// 		if (type.substr(2).compare("y")){ // top or bottom
// 			if (v == sm::Library::Face::Edge::Direction::In){

// 			}

// 		}
// 		else{//left or right

// 		}
// 	}
// }



int main(int argc, char **argv) {
	if (argc != 5) {
		std::cerr <<
			"Usage:\n\t./simple-text-to-smobj-util <in.txt> <library.sf> <out.smobj> <old|new>\n"
			" Where in.txt looks something like this:\n"
			" 	sh sh sh\n"
			"	sh sh sh\n"
			"    ...\n"
			" That is, each line has a list of shorthand names \n"
			<< std::endl;
		return 1;
	}
	std::string in_text = argv[1];
	std::string in_library = argv[2];
	std::string out_smobj = argv[3];
	std::string version = argv[4];
	std::cout << "Will use connections in '" << in_text << "' and faces in library '" << in_library << "' to create smobj '" << out_smobj << "'" << std::endl;

	//-------------------------

	sm::Library library = sm::Library::load(in_library);

	// AD: change the map to work with the new datastruture 
	// map of string to list of FaceWithDirections
	// the string is the input, the list is the potential interpertations.
	// check the edges for determinging direction. 
	std::unordered_map< std::string, std::unordered_map<std::string, FaceWithDirection> > shorthand_to_face;
	
	for (auto const &f : library.faces) {
		FaceWithDirection face_to_add;
		//add the face, if it wasnt made from a derive, it goes to the right and faces forward
		//if made from a derive, then calculate which side it is.
		face_to_add.face = f;
		if (f.derive.from == "") { //no derivation
			face_to_add.direction = Direction::right;
			face_to_add.flip = Flipped::front;
		}
		else { // there is a derivation
			if (f.derive.by == 0b001) {
				face_to_add.direction = Direction::left;
				face_to_add.flip = Flipped::front;
			}
			else if (f.derive.by == 0b010) {
				face_to_add.direction = Direction::right;
				face_to_add.flip = Flipped::back;
			}
			else if (f.derive.by == 0b011) {
				face_to_add.direction = Direction::left;
				face_to_add.flip = Flipped::back;
			}
		}

		//the first two characters as the alias
		std::string shorthand = face_to_add.face.shorthand;


		// if the lookup fails, we will create a list
  		std::unordered_map< std::string, std::unordered_map<std::string, FaceWithDirection>>::iterator got = shorthand_to_face.find(shorthand);
		// std::cout << shorthand << std::endl;
		if (got == shorthand_to_face.end()){
			
			auto ret = shorthand_to_face.emplace(shorthand, std::unordered_map<std::string, FaceWithDirection>{});
			assert(ret.second && "No duplicate face shorthand names.");

			
			std::string key = face_to_add.face.name;
			for (sm::Library::Face::Edge e : face_to_add.face.edges){
				key += e.direction;
				key += e.type;
			}

			ret.first->second.insert({key, face_to_add});

		}
		else { 	// if the lookup is successful, we add it to the list. 
			std::unordered_map<std::string, FaceWithDirection>  face_list = got->second;
			std::string key = face_to_add.face.name;
			for (sm::Library::Face::Edge e : face_to_add.face.edges){
				key += e.direction;
				key += e.type;
			}
			face_list.insert({key, face_to_add});
			got->second = face_list;


		
		}

	}
	std::cout << "library load successful" << std::endl;
	
	//library templates, to be used in layout:
	std::vector< std::vector< glm::vec2 > > templates;

	sm::Mesh mesh;


	

	//----------------------------
	//i want to be able to index on pattern_as_string[rownum][stitchnum]
	std::vector< std::vector< std::string > > pattern_as_string;
	if(version == "new"){
		std::unordered_map<std::string, uint32_t> key_to_L;

		auto get_L = [&mesh, &key_to_L, &templates](sm::Library::Face const &face) -> uint32_t {
			std::string key = face.name;
			for (auto const &e : face.edges) {
				key += std::to_string(static_cast<int>(e.direction));
				key += e.type;
			}
			auto f = key_to_L.find(key);
			if (f != key_to_L.end()) {
				return f->second;
			}
			key_to_L[key] = mesh.library.size();
			mesh.library.emplace_back(face.key());
			templates.emplace_back();
			for (auto const &e : face.edges) {
				templates.back().emplace_back(e.vertex);
			}
			return mesh.library.size()-1;
		};
		{ //take the textfile and fill in the candidates
			

			std::unordered_map< std::string, uint32_t > open_edges;
			
			// the first line is the last set of stitches,
			// so reverse the line order for building from the bottom up
			std::ifstream text(in_text);
			std::string line;
			std::list<std::list<std::string>> reverse_lines;
			// std::vector< std::string > toks;
			while (std::getline(text,line)){
				{ //trim comments:
					auto idx = line.find('#');
					if (idx != std::string::npos) line = line.substr(0,idx);
				}
				std::vector< std::string > toks;
				std::list<std::string> l;
				{
					std::string tok;
					std::istringstream str(line);
					while (str >> tok) {
						l.emplace_back(tok);
					}
				}
				if (l.size() == 0) continue; //row is empty, so we skip
				// for (std::string tok : toks)
				reverse_lines.emplace_front(l);
			}
			
			//pattern_as_string[rownum][stitchnum]
			for (auto const &rl : reverse_lines) {
				pattern_as_string.emplace_back(rl.begin(), rl.end());
			}
			

		}
		//candidates[rownum][stitchnum][faceoption]
		std::vector< std::vector< std::vector< sm::Library::Face const * > > > candidates;


		//First pass
		// here we want to gather all possible stitches. 
		{
			candidates.reserve(pattern_as_string.size());

			for (unsigned int i = 0; i < pattern_as_string.size(); i++){
				std::vector< std::string > row = pattern_as_string.at(i);
				unsigned int rowNumber = i + 1; 
				Direction d; 
				Flipped f;
				if (rowNumber % 2 == 0){
					d = Direction::right;
					f = Flipped::back;
				}
				else{
					d = Direction::left;
					f = Flipped::front; 
				}

				candidates.emplace_back();
				assert(candidates.size() == i + 1);
				candidates.back().reserve(row.size());
				for(unsigned int j = 0; j < row.size(); j++){
					std::string stitch_token = row.at(j);
					// get all possible stitch faces
					auto face_group = shorthand_to_face.find(stitch_token);
					if (face_group == shorthand_to_face.end()) {
						std::cerr << "ERROR: face '" << stitch_token << "' does not appear in library." << std::endl;
						return 1;
					}
					std::vector< sm::Library::Face const * > faces_found; 
					for (auto const &[key,face] : face_group->second){
						if (face.direction != d || face.flip != f) continue;
						if (face.face.edges.size() != 4) continue;
						faces_found.emplace_back(&face.face);
					}
					candidates[i].emplace_back();
					assert(candidates[i].size() == j + 1);
					for (sm::Library::Face const *p : faces_found) {
						candidates[i].back().emplace_back(p);
					}
					
					if (candidates[i].back().empty()){
						std::cerr << "ERROR: stitch '" << stitch_token << "' does not have a 4 sided face that doesnt match" << std::endl;
						return 1;
					}
					
				}
			}
		}
		
		//for each row and column, the number here represents the index of the chosen face from
		// candidates[r][c]. usage is candidates[r][c][face_to_insert]
		std::vector< std::vector< unsigned int > > face_to_insert; 

		//second pass
		{
			//an vector that represents the stitch order of creation
			// i was considering building it in the order of creation (zigzag for crochet)
			// but for the sake of standardizing i did not, but this format will leave the 
			// option for one to change the order of creation depending on the craft
			std::vector< std::pair< unsigned int, unsigned int > > stitch_order; 

			

			
			auto face_fits_here = [&candidates](unsigned int r, unsigned int c, sm::Library::Face const *f) -> bool {
				//for the above, right, left, down face:
				//check that there is some candidate in that direction with matching edge type
				//(NOTE: could restructure so that list of available edge types is computed once instead of for every candidate under test)

				auto edges_match = [](sm::Library::Face::Edge const &a, sm::Library::Face::Edge const &b) {
					if (a.type != b.type) return false;
					//'Any' edges connect to 'Any' edges:
					if (a.direction == sm::Library::Face::Edge::Any) {
						return b.direction == sm::Library::Face::Edge::Any;
					} else if (a.direction == sm::Library::Face::Edge::In) {
						return b.direction == sm::Library::Face::Edge::Out;
					} else if (a.direction == sm::Library::Face::Edge::Out) {
						return b.direction == sm::Library::Face::Edge::In;
					}
					return false;
				};

				auto edge_okay = [f,&edges_match,&candidates](unsigned int nr, unsigned int nc, unsigned int fei, unsigned int nei) -> bool {
					//(alternatively: look for empty edges)
					if (nr >= candidates.size() || nc >= candidates[nr].size()) return true;

					assert(f);
					assert(fei < f->edges.size());
					sm::Library::Face::Edge const &fe = f->edges[fei];
					
					//TODO: if face_to_insert[nr][nc] is not -1U, then check against the indicated face instead of all candidates

					for (sm::Library::Face const *n : candidates[nr][nc]) {
						assert(n);
						assert(nei < n->edges.size());
						sm::Library::Face::Edge const &ne = n->edges[nei];
						if (edges_match(fe, ne)) {
							return true;
						}
					}
					return false;
				};

				if (!edge_okay(r, c+1, 1, 3)) return false;
				if (!edge_okay(r, c-1, 3, 1)) return false;
				if (!edge_okay(r+1, c, 2, 0)) return false;
				if (!edge_okay(r-1, c, 0, 2)) return false;

				return true;
			};

			face_to_insert.reserve(pattern_as_string.size());
			for (unsigned int r = 0; r < pattern_as_string.size(); ++r) {
				face_to_insert.emplace_back(pattern_as_string[r].size(), -1U);
				for (unsigned int i = 0; i < pattern_as_string[r].size(); ++i) {
					stitch_order.emplace_back(r, i);
				}
			}


			unsigned const int max_steps = 100000; 
			unsigned int steps = 0; 
		

			unsigned int stitch_number = 0;
			unsigned int deepest_reached = 0;

			std::vector< unsigned int > next_try(stitch_order.size(), 0);
			while (stitch_number < stitch_order.size()){
				if (steps >= max_steps){
					std::cerr << "ERROR: backtracking ran out of steps." << std::endl;
					return 1;
				}
				deepest_reached = (unsigned int)std::max(deepest_reached, stitch_number);

				unsigned int r = stitch_order[stitch_number].first;
				unsigned int c = stitch_order[stitch_number].second;

				std::vector< sm::Library::Face const * > &current_candidates = candidates[r][c];
				bool fit_found = false;

				//starting from the candidates that have yet to be tried for this stitch
				for (size_t s = next_try[stitch_number]; s < current_candidates.size(); ++s){
					// if it fits
					if (face_fits_here(r,c,current_candidates[s])){
						face_to_insert[r][c] = s;
						next_try[stitch_number] = s+1;
						fit_found = true;
						break;
					}
				}
				

				steps++;
				if (fit_found){
					stitch_number++;
					continue;
				}
				//if here, there is a stitch where no possible fit is good.
				// so we must back up
				//clear the next tries and the face to insert for this stitch
				next_try[stitch_number] = 0;
				face_to_insert[r][c] = -1U;


				//if we can no longer back up, then we failed to find a pattern
				if (stitch_number == 0){
					unsigned int err_r = stitch_order[deepest_reached].first;
					unsigned int err_c = stitch_order[deepest_reached].second;
					std::cerr << "ERROR: no possible solution. Reached stitch (" << err_r<< "), (" << err_c<< ")." << std::endl;
					return 1;

				}
				stitch_number--;
				
			}

		}
		{
			// from the face_to_insert, build the mesh here.
			uint32_t left_edge = 3;
			uint32_t right_edge = 1; 
			uint32_t top_edge = 2;
			uint32_t bottom_edge = 0;

			auto add_face = [&mesh, &get_L](sm::Library::Face const &face) -> uint32_t{
				mesh.faces.emplace_back();

					sm::Mesh::Face &m_face = mesh.faces.back();
					m_face.type = get_L(face);

					for (uint32_t e = 0; e < face.edges.size(); ++e){
						m_face.emplace_back(mesh.vertices.size());
						mesh.vertices.emplace_back(std::numeric_limits<float>::quiet_NaN());
					}

					return mesh.faces.size()-1;	
			};

			//stitch_faces[r][c]
			//this will help us make the connections later. 
			std::vector< std::vector< uint32_t > > stitch_faces;
			for(unsigned int r = 0; r < pattern_as_string.size(); ++r){
				stitch_faces.emplace_back();
				//we can place turning chains and things here
				unsigned int num_stitches_in_row = pattern_as_string[r].size();
				for (unsigned int c = 0; c < num_stitches_in_row; ++c){
					assert(face_to_insert[r][c] != -1U && "second pass should have picked every stitch");

					sm::Library::Face const &face = *candidates[r][c][face_to_insert[r][c]];

					//add face
					stitch_faces[r].emplace_back(add_face(face));
					//connect the faces 
					//left
					//bottom
				}
			}
			auto connect = [&mesh](uint32_t face_a, uint32_t edge_a, uint32_t face_b, uint32_t edge_b) {
				mesh.connections.emplace_back();
				sm::Mesh::Connection &con = mesh.connections.back();
				con.a.face = face_a;
				con.a.edge = edge_a;
				con.b.face = face_b;
				con.b.edge = edge_b;
				con.flip = true;
			};
			for (unsigned int r = 0; r < stitch_faces.size(); ++r){
				std::vector<uint32_t> const &row = stitch_faces[r];
				for (unsigned int c = 0; c + 1 < row.size(); ++c){
					connect(row[c], right_edge, row[c+1], left_edge);
				}
				if (r >0){
					//each stitch sits on the stitch below it
					std::vector<uint32_t> const &below = stitch_faces[r-1];
					for (unsigned int c = 0; c < row.size() && c < below.size(); ++c){
						connect(below[c], top_edge, row[c], bottom_edge);
					}
				}
			
			}

		}


	}
	
	
	
	else{
		{ //parse text file:
			std::unordered_map<std::string, uint32_t> key_to_L;
			auto get_L = [&mesh, &key_to_L, &templates](sm::Library::Face const &face) -> uint32_t {
				std::string key = face.name;
				for (auto const &e : face.edges) {
					key += std::to_string(static_cast<int>(e.direction));
					key += e.type;
				}
				auto f = key_to_L.find(key);
				if (f != key_to_L.end()) {
					return f->second;
				}
				key_to_L[key] = mesh.library.size();
				mesh.library.emplace_back(face.key());
				templates.emplace_back();
				for (auto const &e : face.edges) {
					templates.back().emplace_back(e.vertex);
				}
				return mesh.library.size()-1;
			};

			std::unordered_map< std::string, uint32_t > open_edges;		
			
			// the first line is the last set of stitches,
			// so reverse the line order for building from the bottom up
			std::ifstream text(in_text);
			std::string line;
			std::list<std::list<std::string>> reverse_lines;
			// std::vector< std::string > toks;
			while (std::getline(text,line)){
				{ //trim comments:
					auto idx = line.find('#');
					if (idx != std::string::npos) line = line.substr(0,idx);
				}
				std::vector< std::string > toks;
				std::list<std::string> l;
				{
					std::string tok;
					std::istringstream str(line);
					while (str >> tok) {
						l.emplace_back(tok);
					}
				}
				if (l.size() == 0) continue; //row is empty, so we skip
				// for (std::string tok : toks)
				reverse_lines.emplace_front(l);
			}

			
			unsigned int rowIndex = 1; 
			std::list< sm::Mesh::Connection> previous_row_top_connections;
			std::list< sm::Mesh::Connection> current_row_top_connections;
			std::list< sm::Mesh::Connection> first_row_bottom_connections;
			sm::Mesh::Connection last_turning_chain_bottom_connection;
			sm::Mesh::Connection previous_bottom_chain_right;
			sm::Mesh::Connection previous_left_chain_top;
			sm::Mesh::Connection previous_right_chain_top;
			bool has_previous_left_chain = false;
			bool has_previous_right_chain = false;

			uint32_t left_edge = 3;
			uint32_t right_edge = 1; 
			uint32_t top_edge = 2;
			uint32_t bottom_edge = 0;
			
			for (; rowIndex <= reverse_lines.size(); rowIndex++) {
				auto l = std::next(reverse_lines.begin(),rowIndex-1);
				std::list<std::string> line(*l);
				uint32_t previous_face = -1U;
				uint32_t previous_right_edge = -1U;
				// uint32_t previous_left_edge = -1U;
				current_row_top_connections.clear();
				sm::Mesh::Connection current_left_chain_top;
				sm::Mesh::Connection current_right_chain_top;
				

				for(unsigned int i = 0; i < l->size(); i++) {
					//if it is the first stitch, put the turning chain
					if (i == 0) {
						sm::Library::Face chain_face;
						std::cout << "adding chain to start" << std::endl;
						if (rowIndex % 2 == 0) {
							chain_face = shorthand_to_face.at("chTurnTop").at("ch_edge2-u--ly+ly*l0*x").face;
						}
						else {
							chain_face = shorthand_to_face.at("chTurnBot").at("ch_edge1-u-*l0-ly+ly*x").face;
						}

						mesh.faces.emplace_back();

						sm::Mesh::Face &m_face = mesh.faces.back();
						m_face.type = get_L(chain_face);

						for (uint32_t e = 0; e < chain_face.edges.size(); ++e){
							m_face.emplace_back(mesh.vertices.size());
							mesh.vertices.emplace_back(std::numeric_limits<float>::quiet_NaN());
						}

						uint32_t chain_face_index = mesh.faces.size()-1;	
						previous_face = chain_face_index;
						previous_right_edge = right_edge;
								
						if (has_previous_left_chain) {
							sm::Mesh::Connection con = previous_left_chain_top;

							con.b.face = chain_face_index;
							con.b.edge = bottom_edge;

							mesh.connections.emplace_back(con);
						}

						current_left_chain_top.a.face = chain_face_index;
						current_left_chain_top.a.edge = top_edge;
						current_left_chain_top.flip = true;


						std::cout << "added chain to start" << std::endl;
					}
					//capture the stitch
					std::string stitch_token = *line.begin();
					line.erase(line.begin());
					

					auto face_group = shorthand_to_face.find(stitch_token);
					if (face_group == shorthand_to_face.end()) {
						std::cerr << "ERROR: face '" << stitch_token << "' does not appear in library." << std::endl;
						return 1;
					}
					// AD: from the face with direction list, find the right face based on the state

					std::unordered_map<std::string, FaceWithDirection> const face_with_direction_map = face_group->second;
					sm::Library::Face face;
					//we will do only one type of face for now
					for (auto& [face_name, face_element] : face_with_direction_map){
						Direction d = face_element.direction;
						std::string input_amount = face_element.face.edges.at(0).type.substr(1);
						std::cout << "fe name: "<< face_element.face.name << " " << std::bitset<8>(face_element.face.derive.by) << " " << input_amount << std::endl;						

						Flipped f = face_element.flip;
						if (rowIndex > 1){
							if (rowIndex % 2 == 0){
								if (d == Direction::right && f == Flipped::back && input_amount == "2"){
									face = face_element.face;
									std::cout << "for face "<< i<< ", rowIndex " << rowIndex<< ", face "<< face.name << " is chosen " <<face_element.face.edges.at(0).type << std::endl;	
								}
							}
							else {
								if (d == Direction::left && f == Flipped::front && input_amount == "2"){
									face = face_element.face;
									std::cout << "for face "<< i<< ", rowIndex " << rowIndex<< ", face "<< face.name << " is chosen " << face_element.face.edges.at(0).type<< std::endl;								}
							}
							
						}
						else{
							if (d == Direction::left && f == Flipped::front && input_amount == "1"){
									face = face_element.face;
									std::cout << "for face "<< i<< ", rowIndex " << rowIndex<< ", face "<< face.name << " is chosen " << face_element.face.edges.at(0).type<<std::endl;	
								}
							

						}
					
					}
					

					mesh.faces.emplace_back();
					sm::Mesh::Face &m_face = mesh.faces.back();
					m_face.type = get_L(face);

					for (uint32_t i = 0; i < face.edges.size(); ++i) {
						m_face.emplace_back(mesh.vertices.size());
						mesh.vertices.emplace_back(std::numeric_limits< float >::quiet_NaN());
					}
					uint32_t current_face = mesh.faces.size()-1;
					//edge 1 is right
					//edge 3 is left
					//maybe theres a better way to get this? 
									
					if (previous_face != -1U) {
						mesh.connections.emplace_back();
						sm::Mesh::Connection &con = mesh.connections.back();

						con.a.face = previous_face;
						con.a.edge = previous_right_edge;
						con.b.face = current_face;
						con.b.edge = left_edge;
						con.flip = true;
					}
					previous_face = current_face;
					previous_right_edge = right_edge; 

					current_row_top_connections.emplace_back();
					sm::Mesh::Connection &con_top = current_row_top_connections.back();
					con_top.a.face = current_face;
					con_top.a.edge = top_edge;
					con_top.flip = true;
					if (rowIndex == 1){
						first_row_bottom_connections.emplace_back();
						sm::Mesh::Connection &con_bottom = first_row_bottom_connections.back();
						con_bottom.a.face = current_face;
						con_bottom.a.edge = bottom_edge;
						con_bottom.flip = true;
					}
					

					if (rowIndex >= 2 && !previous_row_top_connections.empty()){ //its not the first row so we should connect to the row below. 
						sm::Mesh::Connection &con_bot = previous_row_top_connections.front();

						con_bot.b.face = current_face;
						con_bot.b.edge = bottom_edge;
						// con.flip = true;
						mesh.connections.emplace_back(con_bot);
						previous_row_top_connections.erase(previous_row_top_connections.begin());

					}
					if(i == l->size() - 1){ //it was the last face, so we place the turn chain
						std::cout << "adding chain to end" << std::endl;
						sm::Library::Face chain_face; 
						if (rowIndex % 2 == 0){
							chain_face = shorthand_to_face.at("chTurnBot").at("ch_edge1-u+*l0*x+ly-ly").face;
						} 
						else {
							chain_face = shorthand_to_face.at("chTurnTop").at("ch_edge2-u+-ly*x*l0+ly").face;
						}
						
						mesh.faces.emplace_back();
						sm::Mesh::Face &m_face = mesh.faces.back();

						m_face.type = get_L(chain_face);
						for (uint32_t i = 0; i < chain_face.edges.size(); ++i) {
							m_face.emplace_back(mesh.vertices.size());
							mesh.vertices.emplace_back(std::numeric_limits< float >::quiet_NaN());
						}

						uint32_t current_face = mesh.faces.size()-1;
						if (rowIndex == 1){
							last_turning_chain_bottom_connection.a.face = current_face;
							last_turning_chain_bottom_connection.a.edge = bottom_edge;
							last_turning_chain_bottom_connection.flip = true;
						}		

						mesh.connections.emplace_back();
						sm::Mesh::Connection &con = mesh.connections.back();

						con.a.face = previous_face;
						con.a.edge = previous_right_edge;
						con.b.face = current_face;
						con.b.edge = left_edge;
						con.flip = true;

						if (has_previous_right_chain) {
							sm::Mesh::Connection vertical = previous_right_chain_top;
							vertical.b.face = current_face;
							vertical.b.edge = bottom_edge;

							mesh.connections.emplace_back(vertical);

						}
						
						current_right_chain_top.a.face = current_face;
						current_right_chain_top.a.edge = top_edge;
						current_right_chain_top.flip = true;


						std::cout << "added chain to end" << std::endl;
					}
					
				}
				//attach the bottom chains
				if (rowIndex == 1){
					

					sm::Library::Face bottom_chain_face = shorthand_to_face.at("ch").at("ch-u+*x+ly+l1-ly").face;
					uint32_t previous_bottom_chain_face = -1U;
					for (sm::Mesh::Connection con : first_row_bottom_connections){
						mesh.faces.emplace_back();
						sm::Mesh::Face &m_face = mesh.faces.back();
						m_face.type = get_L(bottom_chain_face);
						for (uint32_t i = 0; i < bottom_chain_face.edges.size(); ++i) {
							m_face.emplace_back(mesh.vertices.size());
							mesh.vertices.emplace_back(std::numeric_limits< float >::quiet_NaN());
						}
						uint32_t current_face = mesh.faces.size()-1;
						

						con.b.face = current_face;
						con.b.edge = top_edge;
						mesh.connections.emplace_back(con);

						if (previous_bottom_chain_face != -1U) {
							mesh.connections.emplace_back();
							sm::Mesh::Connection &chain_con_bot = mesh.connections.back();

							chain_con_bot.a.face = previous_bottom_chain_face;
							chain_con_bot.a.edge = right_edge;

							chain_con_bot.b.face = current_face;
							chain_con_bot.b.edge = left_edge;

							chain_con_bot.flip = true;
						}

						previous_bottom_chain_face = current_face;
						
					}
					sm::Library::Face bottom_right_turn_chain = shorthand_to_face.at("chTurnBot").at("ch_edge1-u+*l0*x+ly-ly").face;
					mesh.faces.emplace_back();
					sm::Mesh::Face &turn_face = mesh.faces.back();

					turn_face.type = get_L(bottom_right_turn_chain);

					for (uint32_t i = 0; i < bottom_right_turn_chain.edges.size();++i) {
						turn_face.emplace_back(mesh.vertices.size());
						mesh.vertices.emplace_back(std::numeric_limits<float>::quiet_NaN());
					}

					uint32_t bottom_right_turn_face_index = mesh.faces.size()-1;

					if (previous_bottom_chain_face != -1U) {
						mesh.connections.emplace_back();
						sm::Mesh::Connection &turn_horizontal = mesh.connections.back();

						turn_horizontal.a.face = previous_bottom_chain_face;
						turn_horizontal.a.edge = right_edge;
						turn_horizontal.b.face = bottom_right_turn_face_index;
						turn_horizontal.b.edge = left_edge;
						turn_horizontal.flip = true;
					}

					last_turning_chain_bottom_connection.b.face = bottom_right_turn_face_index;

					last_turning_chain_bottom_connection.b.edge = top_edge;

					mesh.connections.emplace_back(last_turning_chain_bottom_connection);
				}
				
				
				previous_row_top_connections = current_row_top_connections;
				previous_left_chain_top = current_left_chain_top;
				previous_right_chain_top = current_right_chain_top;
				
				has_previous_left_chain = true;
				has_previous_right_chain = true;
			}

			//implement the caps on the faces
			sm::Library::Face cap_face = shorthand_to_face.at("cp").at("cap-l2*x*x*x").face;
			for (sm::Mesh::Connection con : previous_row_top_connections){
				mesh.faces.emplace_back();
				sm::Mesh::Face &m_face = mesh.faces.back();
				m_face.type = get_L(cap_face);
				for (uint32_t i = 0; i < cap_face.edges.size(); ++i) {
					m_face.emplace_back(mesh.vertices.size());
					mesh.vertices.emplace_back(std::numeric_limits< float >::quiet_NaN());
				}
				uint32_t current_face = mesh.faces.size()-1;
				con.b.face = current_face;
				con.b.edge = bottom_edge;
				mesh.connections.emplace_back(con);
			}

			if (!open_edges.empty()) {
				std::cerr << "WARNING: the following open edges are not connected:\n";
				for (auto const &oe : open_edges) {
					std::cerr << "   " << oe.first << "\n";
				}
				std::cerr.flush();
			}
			uint32_t removed = 0;
			for (uint32_t i = 0; i < mesh.connections.size(); /* later */) {
				if (mesh.connections[i].b.face == -1U) {
					std::swap(mesh.connections[i], mesh.connections.back());
					mesh.connections.pop_back();
					++removed;
				} else {
					++i;
				}
			}
			if (removed != 0) {
				std::cout << "WARNING: trimmed " << removed << " incomplete connections." << std::endl;
			}
			assert(removed == open_edges.size());
		}


	}
	
	std::cout << "Created mesh with " << mesh.vertices.size() << " vertices, " << mesh.faces.size() << " faces, and " << mesh.connections.size() << " connections." << std::endl;

	//----------------------------

	//center templates:
	for (auto &t : templates) {
		glm::vec2 avg = glm::vec2(0.0f);
		for (auto const &p : t) {
			avg += p;
		}
		avg /= t.size();
		for (auto &p : t) {
			p -= avg;
		}
	}


		{ //basic (2d) position/orientation relaxation for positions:
		assert(templates.size() == mesh.library.size());

		std::vector< glm::vec2 > pts;
		struct Face : std::vector< uint32_t > {
			uint32_t type = -1U;
			float angle = 0.0f;
			glm::vec2 center = glm::vec2(0.0f);
		};
		std::vector< Face > faces;

		{ //set up pts/faces from mesh vertices and connections:
			std::vector< uint32_t > verts_to_ids;
			verts_to_ids.reserve(mesh.vertices.size());
			for (uint32_t i = 0; i < mesh.vertices.size(); ++i) {
				verts_to_ids.emplace_back(i);
			}

			auto unify = [&verts_to_ids](uint32_t i, uint32_t j){
				assert(i < verts_to_ids.size());
				assert(j < verts_to_ids.size());
				uint32_t a = i;
				while (verts_to_ids[a] != a) a = verts_to_ids[a];
				uint32_t b = j;
				while (verts_to_ids[b] != b) b = verts_to_ids[b];
				if (a < b) {
					verts_to_ids[b] = a;
				} else if (b < a) {
					verts_to_ids[a] = b;
				}
				//NOTE: this is not efficient; efficient code would clean up the other pointers during unification.
			};

			for (auto const &c : mesh.connections) {
				assert(c.a.face < mesh.faces.size());
				assert(c.a.edge < mesh.faces[c.a.face].size());
				uint32_t a0 = mesh.faces[c.a.face][c.a.edge];
				uint32_t a1 = mesh.faces[c.a.face][(c.a.edge + 1)%mesh.faces[c.a.face].size()];
				assert(c.b.face < mesh.faces.size());
				assert(c.b.edge < mesh.faces[c.b.face].size());
				uint32_t b0 = mesh.faces[c.b.face][c.b.edge];
				uint32_t b1 = mesh.faces[c.b.face][(c.b.edge + 1)%mesh.faces[c.b.face].size()];
				if (c.flip) {
					unify(a0, b1); unify(a1, b0);
				} else {
					unify(a0, b0); unify(a1, b1);
				}
			}

			std::vector< uint32_t > ids_to_pts(verts_to_ids.size(), -1U);
			std::vector< uint32_t > verts_to_pts;
			verts_to_pts.reserve(mesh.vertices.size());
			for (uint32_t i = 0; i < mesh.vertices.size(); ++i) {
				uint32_t id = i;
				while (verts_to_ids[id] != id) id = verts_to_ids[id];
				assert(id < ids_to_pts.size());
				if (ids_to_pts[id] == -1U) {
					ids_to_pts[id] = pts.size();
					pts.emplace_back(glm::vec2(0.0f));
				}
				verts_to_pts.emplace_back(ids_to_pts[id]);
			}

			faces.reserve(mesh.faces.size());
			for (auto const &f : mesh.faces) {
				faces.emplace_back();
				faces.back().type = f.type;
				for (auto const &v : f) {
					faces.back().emplace_back(verts_to_pts[v]);
				}
			}
		} //end of setup

		//brain-dead iterative solve:
		for (uint32_t pass = 0; pass < 2; ++pass) {
			std::vector< glm::vec2 > old_pts = pts;
			bool converged = false;

			for (uint32_t iter = 0; iter < 100000; ++iter) {

				//update point positions:
				std::vector< glm::vec3 > votes(pts.size(), glm::vec3(0.0f));
				for (auto &f : faces) {
					//regularization:
					if (pass == 0) {
						f.angle = 0.0f; //<-- HACK: ignore rotation during first pass
					} else {
						f.angle *= 0.999f;
					}
	
					glm::vec2 right = glm::vec2(std::cos(f.angle), std::sin(f.angle));
					glm::vec2 up = glm::vec2(-right.y, right.x);
					std::vector< glm::vec2 > const &t = templates[f.type];
					assert(t.size() == f.size());
					for (uint32_t i = 0; i < t.size(); ++i) {
						votes[f[i]] += glm::vec3(right * t[i].x + up * t[i].y + f.center, 1.0f);
					}
				}

				std::swap(old_pts, pts); //store old point positions

				glm::vec2 pts_center = glm::vec2(0.0f);
				for (uint32_t i = 0; i < pts.size(); ++i) {
					pts[i] = glm::vec2(votes[i]) / votes[i].z;
					pts_center += pts[i];
				}
				pts_center /= pts.size();
				for (auto &p : pts) {
					p -= pts_center;
				}
				double absolute_movement = 0.0;
				for (uint32_t i = 0; i < pts.size(); ++i) {
					absolute_movement += std::abs(pts[i].x - old_pts[i].x);
					absolute_movement += std::abs(pts[i].y - old_pts[i].y);
				}
				if (absolute_movement < 1e-4) {
					std::cout << "Pass " << (pass+1) << " converged at iteration " << iter << "." << std::endl;
					converged = true;
					break;
				}
	
				for (auto &f : faces) {
					//update face centers:
					glm::vec2 avg = glm::vec2(0.0f);
					for (auto i : f) {
						avg += pts[i];
					}
					f.center = avg /= f.size();
	
					//determine angles:
					//Port of (javascript) code I used in a lunch talk once:
					float coefCos = 0.0;
					float coefSin = 0.0;
					float coefSinCos = 0.0;
					float coefCos2 = 0.0;
					float coefSin2 = 0.0;
					auto addDeriv = [&](float c, float s, float o) {
						//add derivative of (c * cos(t) + s * sin(t) + o * 1)^2
						//==  2 * (c * cos(t) + s * sin(t) + o * 1) * (c *-sin(t) + s * cos(t))
						coefCos += o * s;
						coefSin += o * -c;
						coefCos2 += c * s;
						coefSin2 += s * -c;
						coefSinCos += (c * -c + s * s);
					};
					std::vector< glm::vec2 > const &t = templates[f.type];
					for (uint32_t i = 0; i < f.size(); ++i) {
						// (offsets[i].x * cos(t) + offsets[i].y *-sin(t) - [real offset].x)^2
						//+(offsets[i].x * sin(t) + offsets[i].y * cos(t) - [real offset].y)^2
						addDeriv(t[i].x, -t[i].y, -pts[f[i]].x + f.center.x);
						addDeriv(t[i].y,  t[i].x, -pts[f[i]].y + f.center.y);
					}
					//end up with *just* coefCos, coefSin.
					if (std::abs(coefSinCos) > 1e-6 || std::abs(coefCos2) > 1e-6 || std::abs(coefSin2) > 1e-6) {
						std::cout << "Unexpected coefs: " << coefCos << " " << coefSin << " " << coefSinCos << " " << coefCos2 << " " << coefSin2 << std::endl;
					}
					if (coefCos == 0.0 && coefSin == 0.0) {
						f.angle = 0.0f;
					} else {
						//Want:
						//coefCos * cos + coefSin * sin = 0.0 [deriv == 0]
						//also:
						//coefSin * cos + -coefCos * sin > 0 [second deriv > 0]
		
						//let len = Math.sqrt(coefCos * coefCos + coefSin * coefSin);
						//f.right.x = coefSin / len;
						//f.right.y =-coefCos / len;
						f.angle = std::atan2(-coefCos, coefSin);
					}
				}
			} //for (iteration)
			if (!converged) {
				std::cout << "Pass " << (pass+1) << " did not converge; continuing anyway." << std::endl;
			}
		} //for (pass)

		//copy results back to mesh:
		assert(faces.size() == mesh.faces.size());
		for (uint32_t f = 0; f < faces.size(); ++f) {
			assert(mesh.faces[f].size() == faces[f].size());
			for (uint32_t i = 0; i < faces[f].size(); ++i) {
				mesh.vertices[mesh.faces[f][i]] = glm::vec3(pts[faces[f][i]], 0.0f);
			}
		}

	}


	std::cout << "Writing '" << out_smobj << "'." << std::endl;
	mesh.save(out_smobj);

	return 0;
}
